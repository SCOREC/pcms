#include "pcms/localization/distributed_localization.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/detail/arrays.hpp"
#include "pcms/utility/detail/memory_spaces.hpp"
#include "pcms/utility/mpi_type.hpp"
#include "pcms/utility/mpi_utilities.hpp"

#include <array>
#include <initializer_list>
#include <string>
#include <utility>

namespace pcms::localization
{

namespace
{

using ExecutionSpace = DeviceMemorySpace::execution_space;

int CommSize(MPI_Comm comm)
{
  int size = 1;
  MPI_Comm_size(comm, &size);
  return size;
}

template <typename T>
Kokkos::View<T*, DeviceMemorySpace> ToDevice(const std::vector<T>& host,
                                             const std::string& label)
{
  Kokkos::View<T*, DeviceMemorySpace> device(label, host.size());
  pcms::detail::CopyHostRank1ViewToDeviceView(
    device, Rank1View<const T, HostMemorySpace>(host.data(), host.size()));
  return device;
}

// per point of `bound`, 1 if it is found, else 0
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

// whether `box` holds point i of `points`
template <int Dim>
KOKKOS_INLINE_FUNCTION bool Holds(
  const AABBox<Dim>& box,
  const Rank2View<const Real, DeviceMemorySpace>& points, LO i)
{
  bool inside = true;
  for (int d = 0; inside && d < Dim; ++d) {
    inside = Kokkos::abs(points(i, d) - box.center[d]) <= box.half_width[d];
  }
  return inside;
}

// per point of `n`, whether it is in one of `lists`
Kokkos::View<bool*, DeviceMemorySpace> Listed(
  LO n, std::initializer_list<Kokkos::View<const LO*, DeviceMemorySpace>> lists)
{
  Kokkos::View<bool*, DeviceMemorySpace> listed("listed", n);
  for (const auto& list : lists) {
    pcms::detail::ForEach(
      "pcms::localization::Listed", static_cast<LO>(list.extent(0)),
      KOKKOS_LAMBDA(const LO k) { listed(list(k)) = true; });
  }
  return listed;
}

} // namespace

template <int Dim>
BoxLocalization<Dim>::BoxLocalization(MPI_Comm comm,
                                      std::optional<AABBox<Dim>> local)
  : comm_(comm)
{
  MPI_Comm_rank(comm, &rank_);
  // centre, then half widths; an empty part's holds no point
  constexpr auto Stride = static_cast<size_t>(2 * Dim);
  std::array<Real, Stride> mine{};
  for (int d = 0; d < Dim; ++d) {
    mine[d] = local ? local->center[d] : 0.0;
    mine[Dim + d] = local ? local->half_width[d] : -1.0;
  }
  const auto gathered =
    pcms::detail::AllGatherAllRanks(comm, mine.data(), int{Stride});
  Kokkos::View<AABBox<Dim>*, HostMemorySpace> boxes("rank_boxes",
                                                    gathered.size() / Stride);
  for (size_t r = 0; r < boxes.extent(0); ++r) {
    for (int d = 0; d < Dim; ++d) {
      boxes(r).center[d] = gathered[r * Stride + d];
      boxes(r).half_width[d] = gathered[r * Stride + Dim + d];
    }
  }
  boxes_ = Kokkos::create_mirror_view_and_copy(DeviceMemorySpace{}, boxes);
}

template <int Dim>
DistributedBind BoxLocalization<Dim>::Localize(
  CoordinateView<DeviceMemorySpace> points, const LocalSearch& here) const
{
  const auto own = here.Bind(std::move(points));
  const auto located = own->LocatedPoints().GetValues();
  const auto missing = own->MissingPoints();
  const auto boxes = boxes_;
  const int rank = rank_;
  const auto num_missing = static_cast<LO>(missing.extent(0));
  const auto num_boxes = static_cast<int>(boxes.extent(0));
  detail::Candidates candidates{Kokkos::View<LO*, DeviceMemorySpace>(
                                  "candidate_offsets", own->NumPoints() + 1),
                                {}};
  const auto offsets = candidates.offsets;
  Kokkos::parallel_for(
    "BoxLocalization::Count",
    Kokkos::RangePolicy<ExecutionSpace>(0, num_missing), KOKKOS_LAMBDA(LO k) {
      const LO i = missing(k);
      for (int r = 0; r < num_boxes; ++r) {
        offsets(i + 1) += r != rank && Holds(boxes(r), located, i) ? 1 : 0;
      }
    });
  LO total = 0;
  Kokkos::parallel_scan(
    "BoxLocalization::Offsets",
    Kokkos::RangePolicy<ExecutionSpace>(1, own->NumPoints() + 1),
    KOKKOS_LAMBDA(LO i, LO & sum, bool final) {
      sum += offsets(i);
      if (final) {
        offsets(i) = sum;
      }
    },
    total);
  candidates.ranks =
    Kokkos::View<int*, DeviceMemorySpace>("candidate_ranks", total);
  const auto ranks = candidates.ranks;
  Kokkos::parallel_for(
    "BoxLocalization::Ranks",
    Kokkos::RangePolicy<ExecutionSpace>(0, num_missing), KOKKOS_LAMBDA(LO k) {
      const LO i = missing(k);
      LO next = offsets(i);
      for (int r = 0; r < num_boxes; ++r) {
        if (r != rank && Holds(boxes(r), located, i)) {
          ranks(next++) = r;
        }
      }
    });
  return detail::RouteAndSelect(comm_, own, candidates, here);
}

template class BoxLocalization<1>;
template class BoxLocalization<2>;
template class BoxLocalization<3>;

DistributedBind detail::RouteAndSelect(MPI_Comm comm,
                                       std::shared_ptr<const BoundPoints> own,
                                       const Candidates& candidates,
                                       const LocalSearch& here)
{
  DistributedBind out;
  auto& routing = out.routing;
  routing.comm = comm;
  routing.here_rows = Kokkos::View<LO*, DeviceMemorySpace>(
    "here_rows", own->FoundPoints().extent(0));
  Kokkos::deep_copy(routing.here_rows, own->FoundPoints());
  const auto missed_here = static_cast<LO>(own->MissingPoints().extent(0));
  LO missed = 0;
  MPI_Allreduce(&missed_here, &missed, 1, utility::GetMPIType(missed), MPI_MAX,
                comm);
  routing.routed = missed > 0;
  if (!routing.routed) {
    out.evaluated = std::move(own);
    return out;
  }

  // the missed points, to their candidate ranks
  const int nranks = CommSize(comm);
  const auto offsets =
    Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, candidates.offsets);
  const auto ranks =
    Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, candidates.ranks);
  std::vector<std::vector<LO>> sent(static_cast<size_t>(nranks));
  for (LO i = 0; i < own->NumPoints(); ++i) {
    for (LO k = offsets(i); k < offsets(i + 1); ++k) {
      sent[static_cast<size_t>(ranks(k))].push_back(i);
    }
  }
  std::vector<int> send_counts(static_cast<size_t>(nranks));
  std::vector<LO> sent_rows;
  for (int r = 0; r < nranks; ++r) {
    const auto& rows = sent[static_cast<size_t>(r)];
    send_counts[static_cast<size_t>(r)] = static_cast<int>(rows.size());
    sent_rows.insert(sent_rows.end(), rows.begin(), rows.end());
  }
  const auto located = own->LocatedPoints();
  const int dim = located.GetCoordinateSystem()->Dimension();
  Kokkos::View<Real**, Kokkos::LayoutRight, DeviceMemorySpace> send_points(
    "sent_points", sent_rows.size(), dim);
  pcms::detail::GatherRows(located.GetValues(),
                           ToDevice(sent_rows, "sent_rows"),
                           MakeRank2View(send_points));
  const auto send_h =
    Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, send_points);
  std::vector<int> recv_counts;
  auto recv = pcms::detail::ExchangeRecords(
    comm, pcms::detail::Scaled(send_counts, dim),
    std::vector<Real>(send_h.data(), send_h.data() + send_h.size()),
    recv_counts);
  for (auto& count : recv_counts) {
    count /= dim;
  }

  // the received points bound here, and whether each is found back
  const auto num_received = recv.size() / static_cast<size_t>(dim);
  Kokkos::View<Real**, DeviceMemorySpace> received_points("received_points",
                                                          num_received, dim);
  const Kokkos::View<const Real**, Kokkos::LayoutRight, HostMemorySpace,
                     Kokkos::MemoryUnmanaged>
    received_h(recv.data(), num_received, dim);
  DeepCopyMismatchLayouts(received_points, received_h);
  const auto received = here.Bind(CoordinateView<DeviceMemorySpace>(
    located.GetCoordinateSystem(), MakeConstRank2View(received_points)));
  const auto answers = pcms::detail::ExchangeRecordsWithKnownCounts(
    comm, recv_counts, FoundHost(*received), send_counts);

  // the lowest rank that finds a point evaluates it
  std::vector<int> winner(static_cast<size_t>(own->NumPoints()), -1);
  std::vector<char> accept(answers.size(), 0);
  std::vector<LO> remote;
  routing.remote_counts.assign(static_cast<size_t>(nranks), 0);
  for (size_t k = 0, r = 0; r < sent.size(); ++r) {
    for (const LO i : sent[r]) {
      auto& w = winner[static_cast<size_t>(i)];
      if (answers[k] != 0 && w < 0) {
        w = static_cast<int>(r);
        accept[k] = 1;
        remote.push_back(i);
        ++routing.remote_counts[r];
      }
      ++k;
    }
  }
  routing.remote_rows = ToDevice(remote, "remote_rows");
  const auto accepted = pcms::detail::ExchangeRecordsWithKnownCounts(
    comm, send_counts, accept, recv_counts);
  std::vector<LO> accepted_rows;
  routing.accepted_counts.assign(static_cast<size_t>(nranks), 0);
  for (size_t k = 0, r = 0; r < recv_counts.size(); ++r) {
    for (int j = 0; j < recv_counts[r]; ++j, ++k) {
      if (accepted[k] != 0) {
        accepted_rows.push_back(static_cast<LO>(k));
        ++routing.accepted_counts[r];
      }
    }
  }
  const std::array<LocalSearch::Rows, 2> parts{
    LocalSearch::Rows{std::move(own), routing.here_rows},
    LocalSearch::Rows{received, ToDevice(accepted_rows, "accepted_rows")}};
  out.evaluated = here.Select(parts);
  return out;
}

DistributedBinding::DistributedBinding(
  std::shared_ptr<const Geometry> geometry, const BindRequest& request,
  const DistributedLocalization& localization, const LocalSearch& here)
  : BoundPoints(std::move(geometry), request),
    localization_(localization),
    here_(here)
{
  Localize();
}

void DistributedBinding::RebindImpl()
{
  Localize();
}

void DistributedBinding::Localize()
{
  bind_ = localization_.Localize(
    CoordinateView<DeviceMemorySpace>(
      pcms::detail::LeafGeometry(*this).GetCoordinateSystem(),
      MakeConstRank2View(LocatedPointValues())),
    here_);
  const auto& routing = bind_.routing;
  if (routing.routed && Policy().mode == OutOfBoundsMode::ERROR) {
    const auto missing = static_cast<size_t>(NumPoints()) -
                         routing.here_rows.extent(0) -
                         routing.remote_rows.extent(0);
    pcms::detail::ThrowIfAnyRankFailed(
      routing.comm, "Bind",
      missing == 0 ? std::string()
                   : std::to_string(missing) +
                       " query point(s) are outside the source's domain");
  }
  SetFound(Listed(NumPoints(), {routing.here_rows, routing.remote_rows}));
}

} // namespace pcms::localization
