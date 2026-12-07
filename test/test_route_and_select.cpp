// detail::RouteAndSelect with hand-made candidates and a search over the
// interval [rank, rank + 1] of each rank (none on every third rank).

#include <mpi.h>

#include <Kokkos_Core.hpp>

#include "pcms/geometry/geometry.hpp"
#include "pcms/localization/distributed_localization.hpp"
#include "pcms/utility/coordinate_systems/cartesian.hpp"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <numeric>
#include <span>
#include <string>
#include <vector>

using pcms::LO;
using pcms::Real;
using pcms::localization::LocalSearch;

namespace
{

int Rank()
{
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  return rank;
}

int Size()
{
  int size = 1;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  return size;
}

void Require(bool condition, const std::string& what)
{
  const int bad_here = condition ? 0 : 1;
  int bad = 0;
  MPI_Allreduce(&bad_here, &bad, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (bad != 0) {
    if (Rank() == 0) {
      std::fprintf(stderr, "FAILED: %s\n", what.c_str());
    }
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
}

// whether rank r's part, [r, r + 1], is empty
bool Empty(int r)
{
  return r % 3 == 2;
}

bool InPart(int r, Real x)
{
  return !Empty(r) && r <= x && x <= r + 1;
}

// the lowest rank whose part holds x, -1 for none
int Lowest(Real x)
{
  for (int r = 0; r < Size(); ++r) {
    if (InPart(r, x)) {
      return r;
    }
  }
  return -1;
}

class Line final : public pcms::Geometry
{
public:
  [[nodiscard]] const std::shared_ptr<const pcms::CoordinateSystem>&
  GetCoordinateSystem() const noexcept override
  {
    return system_;
  }

protected:
  [[nodiscard]] std::shared_ptr<pcms::BoundPoints> BindImpl(
    const pcms::BindRequest& /*request*/) const override
  {
    return nullptr;
  }

private:
  std::shared_ptr<const pcms::CoordinateSystem> system_ =
    pcms::csys::CreateCartesian(1);
};

// the points found in this rank's part
class PartBinding final : public pcms::BoundPoints
{
public:
  PartBinding(std::shared_ptr<const pcms::Geometry> geometry,
              const pcms::BindRequest& request)
    : BoundPoints(std::move(geometry), request)
  {
    RebindImpl();
  }

protected:
  void RebindImpl() override
  {
    const auto points = Kokkos::create_mirror_view_and_copy(
      pcms::HostMemorySpace{}, LocatedPointValues());
    Kokkos::View<bool*, pcms::HostMemorySpace> found("found", NumPoints());
    for (LO i = 0; i < NumPoints(); ++i) {
      found(i) = InPart(Rank(), points(i, 0));
    }
    SetFound(
      Kokkos::create_mirror_view_and_copy(pcms::DeviceMemorySpace{}, found));
  }
};

class PartSearch final : public LocalSearch
{
public:
  [[nodiscard]] std::shared_ptr<pcms::BoundPoints> Bind(
    pcms::CoordinateView<pcms::DeviceMemorySpace> points) const override
  {
    return std::make_shared<PartBinding>(
      line_,
      pcms::BindRequest{std::move(points), {pcms::OutOfBoundsMode::FILL}});
  }

  [[nodiscard]] std::shared_ptr<pcms::BoundPoints> Select(
    std::span<const Rows> parts) const override
  {
    std::vector<Real> x;
    for (const auto& part : parts) {
      const auto points = Kokkos::create_mirror_view_and_copy(
        pcms::HostMemorySpace{}, Points(*part.bind));
      const auto rows =
        Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace{}, part.rows);
      for (size_t k = 0; k < rows.extent(0); ++k) {
        x.push_back(points(rows(k), 0));
      }
    }
    return Bind(Coordinates(x));
  }

  // `x` as coordinates on the device, kept alive by this search
  pcms::CoordinateView<pcms::DeviceMemorySpace> Coordinates(
    const std::vector<Real>& x) const
  {
    Kokkos::View<Real**, pcms::DeviceMemorySpace> device("x", x.size(), 1);
    const auto host = Kokkos::create_mirror_view(device);
    for (size_t i = 0; i < x.size(); ++i) {
      host(i, 0) = x[i];
    }
    Kokkos::deep_copy(device, host);
    storage_.push_back(device);
    return {line_->GetCoordinateSystem(), pcms::MakeConstRank2View(device)};
  }

  static Kokkos::View<Real**, pcms::DeviceMemorySpace> Points(
    const pcms::BoundPoints& bound)
  {
    const auto values = bound.LocatedPoints().GetValues();
    Kokkos::View<Real**, pcms::DeviceMemorySpace> out(
      "points", values.extent(0), values.extent(1));
    Kokkos::parallel_for(
      "points", values.extent(0),
      KOKKOS_LAMBDA(size_t i) { out(i, 0) = values(i, 0); });
    return out;
  }

private:
  std::shared_ptr<const Line> line_ = std::make_shared<const Line>();
  mutable std::vector<Kokkos::View<Real**, pcms::DeviceMemorySpace>> storage_;
};

// every other rank, highest first, for each missed point
pcms::localization::detail::Candidates EveryOtherRank(
  const pcms::BoundPoints& own)
{
  const auto missing = Kokkos::create_mirror_view_and_copy(
    pcms::HostMemorySpace{}, own.MissingPoints());
  std::vector<char> missed(static_cast<size_t>(own.NumPoints()), 0);
  for (size_t k = 0; k < missing.extent(0); ++k) {
    missed[static_cast<size_t>(missing(k))] = 1;
  }
  Kokkos::View<LO*, pcms::HostMemorySpace> offsets("offsets",
                                                   own.NumPoints() + 1);
  std::vector<int> ranks;
  for (LO i = 0; i < own.NumPoints(); ++i) {
    for (int r = Size() - 1; missed[static_cast<size_t>(i)] != 0 && r >= 0;
         --r) {
      if (r != Rank()) {
        ranks.push_back(r);
      }
    }
    offsets(i + 1) = static_cast<LO>(ranks.size());
  }
  Kokkos::View<int*, pcms::HostMemorySpace> ranks_h("ranks", ranks.size());
  std::copy(ranks.begin(), ranks.end(), ranks_h.data());
  return {
    Kokkos::create_mirror_view_and_copy(pcms::DeviceMemorySpace{}, offsets),
    Kokkos::create_mirror_view_and_copy(pcms::DeviceMemorySpace{}, ranks_h)};
}

std::vector<LO> HostRows(const Kokkos::View<LO*, pcms::DeviceMemorySpace>& v)
{
  const auto h =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace{}, v);
  return {h.data(), h.data() + h.extent(0)};
}

// Points over [0, Size()] with every rank's interface points (ties) and one
// point outside: each is evaluated once, by this rank if it finds it, else by
// the lowest rank that does; the evaluated bind lists them in that order.
void CheckRouting()
{
  const int rank = Rank();
  const int nranks = Size();
  std::vector<Real> x{-1.0};
  for (int k = 0; k <= 4 * nranks; ++k) {
    x.push_back(0.25 * k + 0.01 * rank * (k % 4 == 0 ? 0 : 1));
  }
  const PartSearch here;
  const auto own = here.Bind(here.Coordinates(x));
  const auto bind = pcms::localization::detail::RouteAndSelect(
    MPI_COMM_WORLD, own, EveryOtherRank(*own), here);
  const auto& routing = bind.routing;

  const auto here_rows = HostRows(routing.here_rows);
  const auto remote_rows = HostRows(routing.remote_rows);
  std::vector<int> evaluator(x.size(), -1);
  for (const LO i : here_rows) {
    evaluator[static_cast<size_t>(i)] = rank;
  }
  size_t k = 0;
  for (int r = 0; r < nranks; ++r) {
    for (int j = 0; j < routing.remote_counts[static_cast<size_t>(r)]; ++j) {
      evaluator[static_cast<size_t>(remote_rows[k++])] = r;
    }
  }
  bool right = k == remote_rows.size();
  for (size_t i = 0; i < x.size(); ++i) {
    const int want = InPart(rank, x[i]) ? rank : Lowest(x[i]);
    right = right && evaluator[i] == want;
  }
  Require(right, "each point is evaluated by this rank if it finds it, else "
                 "by the lowest rank that does");
  Require(routing.routed, "the points a rank misses are routed");

  std::vector<int> answered(static_cast<size_t>(nranks));
  MPI_Alltoall(routing.accepted_counts.data(), 1, MPI_INT, answered.data(), 1,
               MPI_INT, MPI_COMM_WORLD);
  Require(answered == routing.remote_counts,
          "each rank answers for the points routed to it");

  // the evaluated bind: here_rows, then the accepted points by sender
  const auto evaluated = Kokkos::create_mirror_view_and_copy(
    pcms::HostMemorySpace{}, PartSearch::Points(*bind.evaluated));
  const auto accepted = std::accumulate(
    routing.accepted_counts.begin(), routing.accepted_counts.end(), size_t{0});
  bool layout = evaluated.extent(0) == here_rows.size() + accepted &&
                bind.evaluated->MissingPoints().extent(0) == 0;
  for (size_t i = 0; layout && i < here_rows.size(); ++i) {
    layout = evaluated(i, 0) == x[static_cast<size_t>(here_rows[i])];
  }
  for (size_t i = 0; layout && i < evaluated.extent(0); ++i) {
    layout = InPart(rank, evaluated(i, 0));
  }
  Require(layout, "the evaluated bind holds this rank's points, then those it "
                  "accepted, all in its part");
}

// Each rank queries its own part only: no routing, the evaluated bind is its
// own.
void CheckNoMisses()
{
  const int rank = Rank();
  std::vector<Real> x;
  if (!Empty(rank)) {
    x = {rank + 0.0, rank + 0.5, rank + 1.0};
  }
  const PartSearch here;
  const auto own = here.Bind(here.Coordinates(x));
  const auto bind = pcms::localization::detail::RouteAndSelect(
    MPI_COMM_WORLD, own, EveryOtherRank(*own), here);
  Require(!bind.routing.routed && bind.evaluated == own &&
            bind.routing.here_rows.extent(0) == x.size(),
          "without misses nothing is routed and the own bind is evaluated");
}

} // namespace

int main(int argc, char** argv)
{
  MPI_Init(&argc, &argv);
  {
    const Kokkos::ScopeGuard kokkos(argc, argv);
    CheckRouting();
    CheckNoMisses();
    if (Rank() == 0) {
      std::printf("RouteAndSelect on %d ranks: ok\n", Size());
    }
  }
  MPI_Finalize();
  return 0;
}
