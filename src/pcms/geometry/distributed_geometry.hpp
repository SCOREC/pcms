#ifndef PCMS_GEOMETRY_DISTRIBUTED_GEOMETRY_HPP
#define PCMS_GEOMETRY_DISTRIBUTED_GEOMETRY_HPP

// Private: geometries partitioned over ranks and their routed bound points.

#include "pcms/geometry/bound_points.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"

#include <Kokkos_Core.hpp>
#include <mpi.h>

#include <array>
#include <memory>
#include <optional>
#include <vector>

namespace pcms
{

/// @brief A geometry whose entities are partitioned over the ranks of a
///        communicator. Bind locates the points over the whole decomposition
///        and is collective, unless the hints name this geometry: then the
///        points are bound on this rank's part only, as on one rank.
class DistributedGeometry : public Geometry
{
public:
  /// A bind on this rank's part.
  struct LocalBindResult
  {
    std::shared_ptr<BoundPoints> bound;
    /// per point, whether it lies strictly inside this rank's part, not only
    /// within the tolerance of the search; empty if every found point does
    Kokkos::View<const bool*, DeviceMemorySpace> strictly_inside;
  };

  /// An axis-aligned box, the first dimension entries of each corner used.
  struct Bounds
  {
    std::array<Real, 3> lower{};
    std::array<Real, 3> upper{};
  };

  /// @return whether `owners` names this geometry, one entity per point (also
  ///         for no points)
  [[nodiscard]] bool TakesHints(const OwnerHints& owners,
                                LO num_points) const noexcept override
  {
    return owners.geometry.get() == this &&
           static_cast<LO>(owners.entities.extent(0)) == num_points;
  }

  /// @return whether a rebind of `bound`, bound on this geometry, routes the
  ///         points: on several ranks, unless `bound` is a DistributedBinding
  [[nodiscard]] bool RoutesRebind(const BoundPoints& bound) const;

protected:
  explicit DistributedGeometry(MPI_Comm comm) : comm_(comm) {}

  /// @brief The kind's bind of `request` on this rank's part. Not collective.
  [[nodiscard]] virtual LocalBindResult BindLocally(
    const BindRequest& request) const = 0;

  /// @return a box containing every point BindLocally finds, or none if this
  ///         rank holds nothing
  [[nodiscard]] virtual std::optional<Bounds> LocalBounds() const = 0;

private:
  friend class DistributedBinding;

  [[nodiscard]] std::shared_ptr<BoundPoints> BindImpl(
    const BindRequest& request) const final;

  MPI_Comm comm_;
};

/// @brief Bound points of a DistributedGeometry with points another rank
///        answers for.
///
/// Holds a local bind of every query point and a local bind of the points
/// other ranks sent here, and which rows the ranks exchange. A point lying
/// strictly inside this rank's part is answered here; any other point by the
/// lowest rank it lies strictly inside, else by the lowest rank that finds it
/// within its tolerance, else here if this rank does. Rebind routes the new
/// points again (collective).
class DistributedBinding final : public BoundPoints
{
public:
  /// Collective.
  DistributedBinding(std::shared_ptr<const DistributedGeometry> geometry,
                     const BindRequest& request,
                     DistributedGeometry::LocalBindResult local);

  [[nodiscard]] MPI_Comm GetComm() const noexcept { return geometry_.comm_; }

  /// @return whether some rank answers for points of another: evaluation is
  ///         then collective
  [[nodiscard]] bool Routed() const noexcept { return routed_; }

  /// @return the local bind of every query point, in their order
  [[nodiscard]] const std::shared_ptr<const BoundPoints>& LocalBound()
    const noexcept
  {
    return local_;
  }

  /// @return the local bind of the points other ranks sent, grouped by rank
  [[nodiscard]] const std::shared_ptr<const BoundPoints>& IncomingBound()
    const noexcept
  {
    return incoming_;
  }

  /// @return the query points another rank answers for, grouped by that rank
  [[nodiscard]] Kokkos::View<const LO*, DeviceMemorySpace> RemoteRows()
    const noexcept
  {
    return remote_rows_;
  }

  /// @return per rank, how many of RemoteRows() it answers for
  [[nodiscard]] const std::vector<int>& RemoteCounts() const noexcept
  {
    return remote_counts_;
  }

  /// @return the rows of IncomingBound() this rank answers for, grouped by
  ///         the rank that sent them
  [[nodiscard]] Kokkos::View<const LO*, DeviceMemorySpace> AcceptedRows()
    const noexcept
  {
    return accepted_rows_;
  }

  /// @return per rank, how many of AcceptedRows() it sent
  [[nodiscard]] const std::vector<int>& AcceptedCounts() const noexcept
  {
    return accepted_counts_;
  }

protected:
  void RebindImpl() override;

private:
  // routes the points `local` does not find strictly inside, if `routed`
  void Route(DistributedGeometry::LocalBindResult local, bool routed);

  const DistributedGeometry& geometry_;
  bool routed_ = false;
  std::shared_ptr<const BoundPoints> local_;
  std::shared_ptr<const BoundPoints> incoming_;
  Kokkos::View<LO*, DeviceMemorySpace> remote_rows_;
  std::vector<int> remote_counts_;
  Kokkos::View<LO*, DeviceMemorySpace> accepted_rows_;
  std::vector<int> accepted_counts_;
};

namespace detail
{

/// @return whether Geometry::Rebind may reuse `bound` in place
[[nodiscard]] bool RebindsInPlace(const BoundPoints& bound);

} // namespace detail

} // namespace pcms

#endif // PCMS_GEOMETRY_DISTRIBUTED_GEOMETRY_HPP
