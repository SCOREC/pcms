#ifndef PCMS_GEOMETRY_OWNER_ROUTING_HPP
#define PCMS_GEOMETRY_OWNER_ROUTING_HPP

#include "pcms/geometry/distributed_geometry.hpp"
#include "pcms/localization/candidate_rank_table.hpp"
#include "pcms/localization/overlap.hpp"
#include "pcms/localization/shapes.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/bounding_box.hpp"
#include "pcms/utility/detail/uniform_grid.hpp"
#include "pcms/utility/mpi_type.hpp"
#include "pcms/utility/mpi_utilities.hpp"
#include "pcms/utility/uniform_grid.hpp"

#include <Kokkos_Core.hpp>
#include <mpi.h>

#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

namespace pcms::detail
{

/** The box of `partition`, or none when the rank holds nothing. */
template <int Dim>
[[nodiscard]] std::optional<AABBox<Dim>> BoxOf(const LocalPartition& partition)
{
  if (partition.lower.empty()) {
    return std::nullopt;
  }
  PCMS_ALWAYS_ASSERT(partition.lower.size() == static_cast<size_t>(Dim) &&
                     partition.upper.size() == static_cast<size_t>(Dim));
  AABBox<Dim> box{};
  for (int d = 0; d < Dim; ++d) {
    box.center[d] = (partition.lower[d] + partition.upper[d]) / 2.0;
    box.half_width[d] = (partition.upper[d] - partition.lower[d]) / 2.0;
  }
  return box;
}

/**
 * `divisions`, after checking it is the same on every rank. Collective, so
 * every rank reaches the same verdict and throws together.
 * \throws std::invalid_argument if it differs between ranks or is negative
 */
[[nodiscard]] inline LO AgreedGridDivisions(MPI_Comm comm, LO divisions)
{
  LO lowest = 0;
  LO highest = 0;
  MPI_Allreduce(&divisions, &lowest, 1, utility::GetMPIType(divisions), MPI_MIN,
                comm);
  MPI_Allreduce(&divisions, &highest, 1, utility::GetMPIType(divisions),
                MPI_MAX, comm);
  if (lowest != highest) {
    throw std::invalid_argument(
      "routing grid divisions must be the same on every rank");
  }
  if (lowest < 0) {
    throw std::invalid_argument("routing grid divisions must not be negative");
  }
  return lowest;
}

/**
 * The routing grid, identical on every rank: the box around every rank's
 * part, with `divisions` cells per axis, or about one owned entity per cell
 * when `divisions` is 0. Collective.
 */
template <int Dim>
[[nodiscard]] UniformGrid<Dim> RoutingGrid(MPI_Comm comm,
                                           const LocalPartition& partition,
                                           LO divisions)
{
  divisions = AgreedGridDivisions(comm, divisions);
  const auto box = BoxOf<Dim>(partition);
  Real lower[Dim];
  Real upper[Dim];
  for (int d = 0; d < Dim; ++d) {
    lower[d] = box ? partition.lower[d] : std::numeric_limits<Real>::max();
    upper[d] = box ? partition.upper[d] : std::numeric_limits<Real>::lowest();
  }
  const auto real_type = utility::GetMPIType(Real{});
  MPI_Allreduce(MPI_IN_PLACE, lower, Dim, real_type, MPI_MIN, comm);
  MPI_Allreduce(MPI_IN_PLACE, upper, Dim, real_type, MPI_MAX, comm);
  if (divisions == 0) {
    GO total = 0;
    MPI_Allreduce(&partition.num_owned_entities, &total, 1,
                  utility::GetMPIType(total), MPI_SUM, comm);
    divisions = DivisionsPerAxisForMesh<Dim>(static_cast<LO>(total));
  }
  UniformGrid<Dim> grid{};
  for (int d = 0; d < Dim; ++d) {
    // no rank holds anything: an empty grid at the origin
    if (lower[d] > upper[d]) {
      lower[d] = upper[d] = 0;
    }
    grid.bot_left[d] = lower[d];
    grid.edge_length[d] = upper[d] - lower[d];
    grid.divisions[d] = divisions;
  }
  return grid;
}

// A query point sent to a candidate rank.
template <int Dim>
struct RoutingRequest
{
  LO point; // index on the requesting rank
  Real coords[Dim];
};

// A candidate rank's answer for a point it owns.
struct RoutingReply
{
  LO point; // index on the requesting rank
  LO entity;
};

/**
 * \brief Finds the owner of each query point of a partitioned domain.
 *
 * For each point:
 *  1. The point is done if this rank owns an entity containing it.
 *  2. Otherwise the shared routing table (CandidateRankTable) gives the ranks
 *     that may own it.
 *  3. The point is sent to those ranks, which answer only for entities they
 *     own.
 *  4. If several ranks own an entity containing it (it lies on a partition
 *     interface), the lowest rank wins.
 *
 * What a rank owns is the kind's to say: Locate takes it as a callback.
 */
template <int Dim>
class OwnerRouting
{
public:
  /**
   * Publishes this rank's box and gathers the others'. Collective.
   * \param grid_divisions cells per axis of the routing grid, 0 for about one
   *        owned entity per cell; the same on every rank
   * \throws std::invalid_argument if `grid_divisions` differs between ranks
   */
  OwnerRouting(MPI_Comm comm, const LocalPartition& partition,
               LO grid_divisions = 0)
    : comm_(comm),
      table_(comm, RoutingGrid<Dim>(comm, partition, grid_divisions),
             BoxOf<Dim>(partition)),
      tolerance_(partition.tolerance)
  {
    MPI_Comm_rank(comm_, &rank_);
  }

  /**
   * The owner of each of `points`. Collective.
   * \param here per point, the entity this rank owns that contains it, or -1
   * \param locate_owned the same for the points other ranks send:
   *        `std::vector<LO>(Kokkos::View<const Real**, DeviceMemorySpace>)`
   */
  template <typename LocateOwned>
  [[nodiscard]] std::vector<PointOwner> Locate(
    Kokkos::View<const Real**, DeviceMemorySpace> points,
    const std::vector<LO>& here, const LocateOwned& locate_owned) const
  {
    const auto n_points = static_cast<LO>(points.extent(0));
    PCMS_ALWAYS_ASSERT(here.size() == static_cast<size_t>(n_points));
    PCMS_ALWAYS_ASSERT(n_points == 0 || points.extent(1) == Dim);
    std::vector<PointOwner> owners(static_cast<size_t>(n_points));
    const auto points_h =
      Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, points);
    const auto& grid = table_.GetGrid();
    int nranks = 1;
    MPI_Comm_size(comm_, &nranks);
    AABBox<Dim> reach{};
    for (int d = 0; d < Dim; ++d) {
      reach.half_width[d] = grid.edge_length[d] / 2.0 + tolerance_;
      reach.center[d] = grid.bot_left[d] + grid.edge_length[d] / 2.0;
    }

    // ---- 1. owned here, 2. candidates from the routing table ----
    std::vector<std::vector<RoutingRequest<Dim>>> requests_by_rank(
      static_cast<size_t>(nranks));
    last_routed_ = 0;
    for (LO i = 0; i < n_points; ++i) {
      if (here[static_cast<size_t>(i)] >= 0) {
        owners[static_cast<size_t>(i)] = {rank_, here[static_cast<size_t>(i)]};
        continue;
      }
      RoutingRequest<Dim> request{};
      request.point = i;
      Point<Dim> query{};
      for (int d = 0; d < Dim; ++d) {
        query.coords[d] = points_h(i, d);
        request.coords[d] = points_h(i, d);
      }
      // Outside the global box no entity can contain the point, so no rank is
      // asked about it.
      if (!Overlaps(query, reach)) {
        continue;
      }
      ++last_routed_;
      // This rank already answered for what it owns, so it never asks itself.
      for (const int candidate : table_.CandidatesForPoint(query.coords)) {
        if (candidate != rank_) {
          requests_by_rank[static_cast<size_t>(candidate)].push_back(request);
        }
      }
    }

    // The exchange is collective, so whether to run it is decided on the
    // global total: a rank with nothing to send still joins if another sends.
    LO send_total = 0;
    for (const auto& requests : requests_by_rank) {
      send_total += static_cast<LO>(requests.size());
    }
    LO global_total = 0;
    MPI_Allreduce(&send_total, &global_total, 1,
                  utility::GetMPIType(send_total), MPI_SUM, comm_);
    if (global_total == 0) {
      return owners;
    }

    // ---- 3. send to the candidates, which answer for what they own ----
    std::vector<int> send_counts(static_cast<size_t>(nranks));
    std::vector<RoutingRequest<Dim>> send;
    for (int r = 0; r < nranks; ++r) {
      const auto& requests = requests_by_rank[static_cast<size_t>(r)];
      send_counts[static_cast<size_t>(r)] = static_cast<int>(requests.size());
      send.insert(send.end(), requests.begin(), requests.end());
    }
    std::vector<int> recv_counts;
    const auto received =
      ExchangeRecords(comm_, send_counts, send, recv_counts);

    Kokkos::View<Real**, DeviceMemorySpace> remote_points("remote query points",
                                                          received.size(), Dim);
    auto remote_h = Kokkos::create_mirror_view(remote_points);
    for (size_t t = 0; t < received.size(); ++t) {
      for (int d = 0; d < Dim; ++d) {
        remote_h(t, d) = received[t].coords[d];
      }
    }
    Kokkos::deep_copy(remote_points, remote_h);
    const std::vector<LO> remote_owned = locate_owned(
      Kokkos::View<const Real**, DeviceMemorySpace>(remote_points));
    PCMS_ALWAYS_ASSERT(remote_owned.size() == received.size());

    std::vector<int> reply_counts(static_cast<size_t>(nranks), 0);
    std::vector<RoutingReply> replies;
    size_t t = 0;
    for (int r = 0; r < nranks; ++r) {
      for (int k = 0; k < recv_counts[static_cast<size_t>(r)]; ++k, ++t) {
        if (remote_owned[t] < 0) {
          continue;
        }
        replies.push_back({received[t].point, remote_owned[t]});
        ++reply_counts[static_cast<size_t>(r)];
      }
    }

    // ---- 4. receive the answers; the lowest owning rank wins ----
    std::vector<int> reply_recv_counts;
    const auto answers =
      ExchangeRecords(comm_, reply_counts, replies, reply_recv_counts);
    // Answers arrive grouped by source rank in ascending order, so the first
    // answer seen for a point is the lowest rank's.
    t = 0;
    for (int r = 0; r < nranks; ++r) {
      for (int k = 0; k < reply_recv_counts[static_cast<size_t>(r)]; ++k, ++t) {
        const auto& a = answers[t];
        if (a.point < 0 || a.point >= n_points) {
          continue;
        }
        auto& owner = owners[static_cast<size_t>(a.point)];
        if (owner.rank >= 0) {
          continue;
        }
        owner = {r, a.entity};
      }
    }
    return owners;
  }

  /** The routing table the candidate ranks are taken from. */
  [[nodiscard]] const CandidateRankTable<Dim>& GetTable() const noexcept
  {
    return table_;
  }

  /** How many points the last Locate sent to another rank (diagnostics). */
  [[nodiscard]] std::size_t LastRoutedPointCount() const noexcept
  {
    return last_routed_;
  }

private:
  MPI_Comm comm_;
  int rank_ = 0;
  CandidateRankTable<Dim> table_;
  // how far outside its part a rank still accepts a point
  Real tolerance_ = 0;
  mutable std::size_t last_routed_ = 0;
};

} // namespace pcms::detail

#endif // PCMS_GEOMETRY_OWNER_ROUTING_HPP
