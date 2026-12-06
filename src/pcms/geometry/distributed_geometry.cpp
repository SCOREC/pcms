#include "pcms/geometry/distributed_geometry.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/mpi_type.hpp"
#include "pcms/utility/mpi_utilities.hpp"

#include <exception>
#include <functional>
#include <string>
#include <utility>

namespace pcms
{

namespace
{

using LocalBindResult = DistributedGeometry::LocalBindResult;

int CommSize(MPI_Comm comm)
{
  int size = 1;
  MPI_Comm_size(comm, &size);
  return size;
}

OutOfBoundsPolicy FillPolicy(const OutOfBoundsPolicy& policy)
{
  return OutOfBoundsPolicy{OutOfBoundsMode::FILL, policy.fill_value};
}

// per point of `bound`, whether it is found
std::vector<char> FoundHost(const BoundPoints& bound)
{
  std::vector<char> found(static_cast<size_t>(bound.NumPoints()), 1);
  const auto missing = Kokkos::create_mirror_view_and_copy(
    HostMemorySpace{}, bound.MissingPoints());
  for (size_t k = 0; k < missing.extent(0); ++k) {
    found[static_cast<size_t>(missing(k))] = 0;
  }
  return found;
}

// per point of `local`: 2 if found strictly inside the part, 1 if found
// within the tolerance only, else 0
std::vector<char> StatusHost(const LocalBindResult& local)
{
  auto status = FoundHost(*local.bound);
  const bool all = local.strictly_inside.extent(0) == 0;
  const auto strictly = Kokkos::create_mirror_view_and_copy(
    HostMemorySpace{}, local.strictly_inside);
  for (size_t i = 0; i < status.size(); ++i) {
    status[i] = status[i] == 0 ? 0 : (all || strictly(i) ? 2 : 1);
  }
  return status;
}

// the points of `local` not found strictly inside the part
LO CountNotHere(const LocalBindResult& local)
{
  using Policy = Kokkos::RangePolicy<DeviceMemorySpace::execution_space>;
  const auto strictly = local.strictly_inside;
  const auto missing = local.bound->MissingPoints();
  if (strictly.extent(0) == 0) {
    return static_cast<LO>(missing.extent(0));
  }
  LO outside = 0;
  Kokkos::parallel_reduce(
    "DistributedGeometry::CountOutside", Policy(0, strictly.extent(0)),
    KOKKOS_LAMBDA(const LO i, LO& count) { count += strictly(i) ? 0 : 1; },
    outside);
  LO missing_inside = 0;
  Kokkos::parallel_reduce(
    "DistributedGeometry::CountMissing", Policy(0, missing.extent(0)),
    KOKKOS_LAMBDA(const LO k, LO& count) {
      count += strictly(missing(k)) ? 1 : 0;
    },
    missing_inside);
  return outside + missing_inside;
}

template <typename T>
Kokkos::View<T*, DeviceMemorySpace> ToDevice(const std::vector<T>& host)
{
  Kokkos::View<T*, DeviceMemorySpace> device("distributed_rows", host.size());
  Kokkos::deep_copy(
    device, Kokkos::View<const T*, HostMemorySpace, Kokkos::MemoryUnmanaged>(
              host.data(), host.size()));
  return device;
}

// `bind`, a local bind, and the number of points over all ranks not strictly
// inside the part of their rank; throws on every rank if a bind failed.
// Collective.
std::pair<LocalBindResult, LO> BindHere(
  MPI_Comm comm, const std::function<LocalBindResult()>& bind)
{
  LocalBindResult local;
  std::string error;
  LO counts[2] = {0, 0};
  try {
    local = bind();
    counts[1] = CountNotHere(local);
  } catch (const std::exception& e) {
    error = e.what();
    counts[0] = 1;
  }
  MPI_Allreduce(MPI_IN_PLACE, counts, 2, utility::GetMPIType(LO{}), MPI_SUM,
                comm);
  if (counts[0] != 0) {
    throw pcms_error(
      "DistributedGeometry::Bind: " +
      (error.empty() ? std::string("failed on another rank") : error));
  }
  return {std::move(local), counts[1]};
}

// per rank, the ranks whose box contains each point of `points` not `here`,
// this rank excluded. Collective.
std::vector<std::vector<LO>> Candidates(
  MPI_Comm comm, const std::optional<DistributedGeometry::Bounds>& bounds,
  Kokkos::View<const Real**, DeviceMemorySpace> points,
  const std::vector<char>& status)
{
  int rank = 0;
  int nranks = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nranks);
  const int dim = static_cast<int>(points.extent(1));
  // per rank: whether it holds anything, then its lower and upper corners
  constexpr int Stride = 7;
  std::array<Real, Stride> mine{};
  mine[0] = bounds ? 1 : 0;
  for (int d = 0; bounds && d < dim; ++d) {
    mine[1 + d] = bounds->lower[d];
    mine[4 + d] = bounds->upper[d];
  }
  const auto boxes = detail::AllGatherAllRanks(comm, mine.data(), Stride);
  const auto points_h =
    Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, points);
  std::vector<std::vector<LO>> sent(static_cast<size_t>(nranks));
  for (size_t i = 0; i < status.size(); ++i) {
    if (status[i] == 2) {
      continue;
    }
    for (int r = 0; r < nranks; ++r) {
      const Real* box = &boxes[static_cast<size_t>(r) * Stride];
      bool inside = r != rank && box[0] != 0;
      for (int d = 0; inside && d < dim; ++d) {
        inside = box[1 + d] <= points_h(i, d) && points_h(i, d) <= box[4 + d];
      }
      if (inside) {
        sent[static_cast<size_t>(r)].push_back(static_cast<LO>(i));
      }
    }
  }
  return sent;
}

} // namespace

std::shared_ptr<BoundPoints> DistributedGeometry::BindImpl(
  const BindRequest& request) const
{
  if (CommSize(comm_) == 1 || request.owners.geometry.get() == this) {
    return BindLocally(request).bound;
  }
  BindRequest fill = request;
  fill.policy = FillPolicy(request.policy);
  auto [local, not_here] = BindHere(comm_, [&] { return BindLocally(fill); });
  if (not_here > 0) {
    return std::make_shared<DistributedBinding>(
      std::static_pointer_cast<const DistributedGeometry>(shared_from_this()),
      request, std::move(local));
  }
  if (request.policy.mode == OutOfBoundsMode::FILL) {
    return std::move(local.bound);
  }
  // the caller's policy, locating again from the records of the bind
  BindRequest again = request;
  again.previous = std::move(local.bound);
  return Forward(*this, std::move(again));
}

bool DistributedGeometry::RoutesRebind(const BoundPoints& bound) const
{
  return CommSize(comm_) > 1 &&
         dynamic_cast<const DistributedBinding*>(&bound) == nullptr;
}

DistributedBinding::DistributedBinding(
  std::shared_ptr<const DistributedGeometry> geometry,
  const BindRequest& request, LocalBindResult local)
  : BoundPoints(geometry, request), geometry_(*geometry)
{
  Route(std::move(local), true);
}

void DistributedBinding::RebindImpl()
{
  const auto found = FoundHost(*this);
  Kokkos::View<bool*, HostMemorySpace> found_h("levels_found", found.size());
  for (size_t i = 0; i < found.size(); ++i) {
    found_h(i) = found[i] != 0;
  }
  BindRequest fill{
    CoordinateView<DeviceMemorySpace>(geometry_.GetCoordinateSystem(),
                                      MakeConstRank2View(LocatedPointValues())),
    FillPolicy(Policy()),
    {},
    detail::Levels(*this),
    Kokkos::create_mirror_view_and_copy(DeviceMemorySpace{}, found_h)};
  auto [local, not_here] =
    BindHere(GetComm(), [&] { return geometry_.BindLocally(fill); });
  Route(std::move(local), not_here > 0);
}

void DistributedBinding::Route(LocalBindResult local, bool routed)
{
  const MPI_Comm comm = GetComm();
  const int nranks = CommSize(comm);
  const auto n = static_cast<size_t>(NumPoints());
  const auto& system = geometry_.GetCoordinateSystem();
  const int dim = system->Dimension();
  const auto status = StatusHost(local);
  local_ = std::move(local.bound);
  routed_ = routed;
  remote_counts_.assign(static_cast<size_t>(nranks), 0);
  accepted_counts_.assign(static_cast<size_t>(nranks), 0);

  // the points not here, to the ranks whose box holds them
  std::vector<std::vector<LO>> sent(static_cast<size_t>(nranks));
  if (routed) {
    sent =
      Candidates(comm, geometry_.LocalBounds(), LocatedPointValues(), status);
  }
  std::vector<int> send_counts(static_cast<size_t>(nranks), 0);
  std::vector<Real> send_coords;
  const auto points = Kokkos::create_mirror_view_and_copy(HostMemorySpace{},
                                                          LocatedPointValues());
  for (int r = 0; r < nranks; ++r) {
    const auto& rows = sent[static_cast<size_t>(r)];
    send_counts[static_cast<size_t>(r)] = static_cast<int>(rows.size());
    for (const LO i : rows) {
      for (int d = 0; d < dim; ++d) {
        send_coords.push_back(points(i, d));
      }
    }
  }
  std::vector<int> recv_counts(static_cast<size_t>(nranks), 0);
  std::vector<Real> recv_coords;
  if (routed) {
    recv_coords = detail::ExchangeRecords(
      comm, detail::Scaled(send_counts, dim), send_coords, recv_counts);
    for (auto& count : recv_counts) {
      count /= dim;
    }
  }

  // the received points bound here
  const auto num_received = recv_coords.size() / static_cast<size_t>(dim);
  Kokkos::View<Real**, DeviceMemorySpace> received("received_points",
                                                   num_received, dim);
  const Kokkos::View<const Real**, Kokkos::LayoutRight, HostMemorySpace,
                     Kokkos::MemoryUnmanaged>
    received_h(recv_coords.data(), num_received, dim);
  DeepCopyMismatchLayouts(received, received_h);
  std::vector<char> replies;
  std::string error;
  try {
    auto incoming = geometry_.BindLocally(BindRequest{
      CoordinateView<DeviceMemorySpace>(system, MakeConstRank2View(received)),
      FillPolicy(Policy())});
    replies = StatusHost(incoming);
    incoming_ = std::move(incoming.bound);
  } catch (const std::exception& e) {
    error = e.what();
  }
  if (routed) {
    detail::ThrowIfAnyRankFailed(comm, "DistributedGeometry::Bind", error);
  } else if (!error.empty()) {
    throw pcms_error("DistributedGeometry::Bind: " + error);
  }

  // per point sent, the lowest strict replier, else the lowest tolerant one
  std::vector<int> winner(n, -1);
  if (routed) {
    const auto answers = detail::ExchangeRecordsWithKnownCounts(
      comm, recv_counts, replies, send_counts);
    std::vector<char> strict(n, 0);
    size_t k = 0;
    for (int r = 0; r < nranks; ++r) {
      for (const LO i : sent[static_cast<size_t>(r)]) {
        const auto row = static_cast<size_t>(i);
        if (answers[k] == 2 && strict[row] == 0) {
          winner[row] = r;
          strict[row] = 1;
        } else if (answers[k] == 1 && winner[row] < 0) {
          winner[row] = r;
        }
        ++k;
      }
    }
    std::vector<char> accept(answers.size(), 0);
    std::vector<LO> remote;
    k = 0;
    for (int r = 0; r < nranks; ++r) {
      for (const LO i : sent[static_cast<size_t>(r)]) {
        if (winner[static_cast<size_t>(i)] == r) {
          accept[k] = 1;
          remote.push_back(i);
          ++remote_counts_[static_cast<size_t>(r)];
        }
        ++k;
      }
    }
    // each candidate learns which of its replies were taken
    const auto accepted = detail::ExchangeRecordsWithKnownCounts(
      comm, send_counts, accept, recv_counts);
    std::vector<LO> rows;
    k = 0;
    for (int r = 0; r < nranks; ++r) {
      for (int j = 0; j < recv_counts[static_cast<size_t>(r)]; ++j, ++k) {
        if (accepted[k] != 0) {
          rows.push_back(static_cast<LO>(k));
          ++accepted_counts_[static_cast<size_t>(r)];
        }
      }
    }
    remote_rows_ = ToDevice(remote);
    accepted_rows_ = ToDevice(rows);
  } else {
    remote_rows_ = {};
    accepted_rows_ = {};
  }

  // found here, by another rank, or here within the tolerance
  Kokkos::View<bool*, HostMemorySpace> found("found", n);
  LO missing = 0;
  for (size_t i = 0; i < n; ++i) {
    found(i) = status[i] != 0 || winner[i] >= 0;
    missing += found(i) ? 0 : 1;
  }
  if (routed && Policy().mode == OutOfBoundsMode::ERROR) {
    LO any = 0;
    MPI_Allreduce(&missing, &any, 1, utility::GetMPIType(missing), MPI_MAX,
                  comm);
    if (any > 0) {
      throw pcms_error("Bind: " + std::to_string(missing) +
                       " query point(s) of this rank, or of another, are "
                       "outside the source's domain");
    }
  }
  SetFound(Kokkos::create_mirror_view_and_copy(DeviceMemorySpace{}, found));
}

bool detail::RebindsInPlace(const BoundPoints& bound)
{
  const auto* distributed =
    dynamic_cast<const DistributedGeometry*>(&LeafGeometry(bound));
  return distributed == nullptr || !distributed->RoutesRebind(bound);
}

} // namespace pcms
