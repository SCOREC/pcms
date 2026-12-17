// Binds and evaluation on partitioned Omega_h meshes, against the evaluation
// on this rank's part and against the closed form.

#include "distributed_test_utils.hpp"

#include <mpi.h>

#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>

#include "pcms/backends/omega_h/omega_h.hpp"
#include "pcms/field/coordinate_map.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/function_spaces.hpp"
#include "pcms/localization/distributed_localization.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/coordinate_systems/cartesian.hpp"
#include "pcms/utility/mpi_type.hpp"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <memory>
#include <vector>

using distributed_test::Linear;
using distributed_test::LinearField;
using distributed_test::require;
using pcms::LO;
using pcms::Real;

namespace
{

// the fill value of the reference at points outside this rank's part
constexpr Real NotDefinedHere = -1.0e300;

using HostValues =
  Kokkos::View<Real**, pcms::DeviceMemorySpace>::host_mirror_type;

// Query coordinates on the device with their coordinate view.
struct QueryCoords
{
  Kokkos::View<Real**, pcms::DeviceMemorySpace> storage;
  pcms::CoordinateView<pcms::DeviceMemorySpace> view;
};

QueryCoords MakeQueryCoords(const std::vector<Real>& interleaved, int dim)
{
  const LO n = static_cast<LO>(interleaved.size()) / dim;
  Kokkos::View<Real**, pcms::HostMemorySpace> host("query host", n, dim);
  for (LO i = 0; i < n; ++i) {
    for (int d = 0; d < dim; ++d) {
      host(i, d) = interleaved[static_cast<size_t>(i) * dim + d];
    }
  }
  Kokkos::View<Real**, pcms::DeviceMemorySpace> device("query device", n, dim);
  pcms::DeepCopyMismatchLayouts(device, host);
  return QueryCoords{
    device, pcms::CoordinateView<pcms::DeviceMemorySpace>(
              pcms::csys::CreateCartesian(dim), pcms::MakeRank2View(device))};
}

std::shared_ptr<const pcms::Geometry> MakeGeometry(Omega_h::Mesh& mesh)
{
  return pcms::omega_h::CreateGeometry(mesh,
                                       pcms::csys::CreateCartesian(mesh.dim()));
}

std::shared_ptr<const pcms::FunctionSpace> MakeSpace(
  std::shared_ptr<const pcms::Geometry> geometry, int order,
  pcms::LagrangeBackend backend = pcms::LagrangeBackend::OmegaH)
{
  pcms::LagrangeOptions options;
  options.backend = backend;
  return pcms::CreateLagrangeSpace(std::move(geometry), order, 1, options);
}

LO Sum(Omega_h::CommPtr comm, LO value)
{
  return comm->allreduce(value, Omega_h_Op::OMEGA_H_SUM);
}

Real SumReal(Omega_h::CommPtr comm, Real value)
{
  return comm->allreduce(value, Omega_h_Op::OMEGA_H_SUM);
}

// Linear at point i of `points`
Real LinearAt(const std::vector<Real>& points, LO i, int dim)
{
  return Linear(
    [&](int d) {
      return points[static_cast<size_t>(i) * dim + static_cast<size_t>(d)];
    },
    dim, 0);
}

// The values of `evaluator` for `field`, on the host.
HostValues EvaluateToHost(const pcms::PointEvaluator<Real>& evaluator,
                          const pcms::Field<Real>& field)
{
  Kokkos::View<Real**, pcms::DeviceMemorySpace> got("got",
                                                    evaluator.NumPoints(), 1);
  evaluator.Evaluate(field,
                     pcms::ValueView<Real, pcms::DeviceMemorySpace>(
                       evaluator.OutputBasis(field), pcms::MakeRank2View(got)));
  return Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), got);
}

HostValues EvaluateToHost(const pcms::FunctionSpace& space,
                          std::shared_ptr<const pcms::BoundPoints> bound,
                          const pcms::Field<Real>& field)
{
  return EvaluateToHost(*space.CreatePointEvaluator<Real>(std::move(bound)),
                        field);
}

// The routing of a bind over the ranks, none for a bind on this rank's part.
const pcms::localization::PointRouting* RoutingOf(
  const std::shared_ptr<const pcms::BoundPoints>& bound)
{
  const auto* distributed =
    dynamic_cast<const pcms::localization::DistributedBinding*>(bound.get());
  return distributed != nullptr ? &distributed->Localization().routing
                                : nullptr;
}

// How many query points other ranks answer for.
LO RoutedPointCount(const std::shared_ptr<const pcms::BoundPoints>& bound)
{
  const auto* routing = RoutingOf(bound);
  return routing != nullptr ? static_cast<LO>(routing->remote_rows.extent(0))
                            : 0;
}

// Whether some rank evaluates points of another.
bool Routed(const std::shared_ptr<const pcms::BoundPoints>& bound)
{
  const auto* routing = RoutingOf(bound);
  return routing != nullptr && routing->routed;
}

// How many values differ from Linear at the points by more than `tol`.
LO CountWrong(const HostValues& got, const std::vector<Real>& points, int dim,
              Real tol = 1e-10)
{
  LO wrong = 0;
  for (LO i = 0; i < static_cast<LO>(got.extent(0)); ++i) {
    wrong += std::fabs(got(i, 0) - LinearAt(points, i, dim)) > tol ? 1 : 0;
  }
  return wrong;
}

// The evaluation on this rank's part only: a bind with hints of the geometry
// (any entity; verified), NotDefinedHere outside the part.
HostValues LocalReference(const pcms::FunctionSpace& space,
                          const pcms::Field<Real>& field,
                          const QueryCoords& coords, int dim)
{
  const auto geometry = space.GetGeometry();
  const auto n = static_cast<LO>(coords.storage.extent(0));
  Kokkos::View<LO*, pcms::DeviceMemorySpace> entities("any_element", n);
  pcms::OutOfBoundsPolicy policy{pcms::OutOfBoundsMode::FILL, NotDefinedHere};
  const auto bound = geometry->Bind(
    coords.view, pcms::OwnerHints{geometry, dim, entities}, policy);
  require(RoutingOf(bound) == nullptr,
          "a bind with hints of the geometry was routed");
  return EvaluateToHost(space, bound, field);
}

// The field's owned values times `scale`, synchronized.
void Scale(pcms::Function<Real>& field, Real scale)
{
  const auto owned = field.GetDOFHolderDataHost().GetValues();
  Kokkos::View<Real**, Kokkos::LayoutRight, pcms::HostMemorySpace> values(
    "scaled", owned.extent(0), owned.extent(1));
  for (size_t i = 0; i < owned.extent(0); ++i) {
    values(i, 0) = scale * owned(i, 0);
  }
  field.SetDOFHolderDataHost(pcms::ValueView<const Real, pcms::HostMemorySpace>(
    field.GetData().GetValueBasis(), pcms::MakeConstRank2View(values)));
}

// Every owned centroid, bound on every rank: equals the evaluation on this
// rank's part where that is defined, and the closed form everywhere.
template <int Dim>
void CheckAgreesWithLocal(Omega_h::Mesh& mesh, int order,
                          pcms::LagrangeBackend backend)
{
  const auto comm = mesh.comm();
  const auto space = MakeSpace(MakeGeometry(mesh), order, backend);
  auto field = LinearField(*space);
  const auto gathered = distributed_test::GatherOwnedCentroids(mesh);
  const auto coords = MakeQueryCoords(gathered.coords, Dim);
  const auto reference = LocalReference(*space, field, coords, Dim);

  const auto bound = space->GetGeometry()->Bind(coords.view);
  const auto evaluator = space->CreatePointEvaluator<Real>(bound);
  const auto got = EvaluateToHost(*evaluator, field);
  LO compared = 0;
  LO not_local = 0;
  LO mismatch = 0;
  for (LO i = 0; i < gathered.total; ++i) {
    if (reference(i, 0) == NotDefinedHere) {
      ++not_local;
      continue;
    }
    ++compared;
    mismatch += std::fabs(got(i, 0) - reference(i, 0)) > 1e-10 ? 1 : 0;
  }
  const LO routed = Sum(comm, RoutedPointCount(bound));
  const LO total_compared = Sum(comm, compared);
  const LO total_not_local = Sum(comm, not_local);
  if (comm->rank() == 0) {
    std::printf("%dD order %d: %d points per rank, %lld routed in all, %lld "
                "compared with the local evaluation, %lld beyond it\n",
                Dim, order, gathered.total, static_cast<long long>(routed),
                static_cast<long long>(total_compared),
                static_cast<long long>(total_not_local));
  }
  require(Sum(comm, mismatch) == 0,
          "the evaluation disagrees with the local evaluation");
  require(Sum(comm, CountWrong(got, gathered.coords, Dim)) == 0,
          "the evaluation does not reproduce a linear field");
  require(total_not_local > 0, "every point was on every rank's part");
  require(routed > 0, "no point was routed");

  // a second Evaluate reads the coefficients as they are
  Scale(field, 3.0);
  const auto second = EvaluateToHost(*evaluator, field);
  LO not_scaled = 0;
  for (LO i = 0; i < gathered.total; ++i) {
    not_scaled += std::fabs(second(i, 0) - 3.0 * got(i, 0)) > 1e-9 ? 1 : 0;
  }
  require(Sum(comm, not_scaled) == 0,
          "a repeated evaluation used the old coefficients");
}

// Points on this rank's part: no routing, with the caller's policy.
template <int Dim>
void CheckLocalPointsStayLocal(Omega_h::Mesh& mesh)
{
  const auto comm = mesh.comm();
  const auto space = MakeSpace(MakeGeometry(mesh), 1);
  const auto field = LinearField(*space);
  const auto centroids =
    Omega_h::HostRead<Real>(pcms::utility::get_entity_centroids(mesh, Dim));
  const std::vector<Real> mine(centroids.data(),
                               centroids.data() + centroids.size());
  const auto coords = MakeQueryCoords(mine, Dim);
  const auto bound = space->GetGeometry()->Bind(coords.view);
  require(!Routed(bound), "points on this rank's part were routed");
  require(bound->Policy().mode == pcms::OutOfBoundsMode::ERROR,
          "a bind lost the caller's policy");
  const auto got = EvaluateToHost(*space, bound, field);
  require(Sum(comm, CountWrong(got, mine, Dim)) == 0,
          "a local bind evaluates wrongly");
  if (comm->rank() == 0) {
    std::printf("%dD local points: not routed\n", Dim);
  }
}

// Order 0 at element vertices: each value is an element's value, the same for
// a bind repeated.
template <int Dim>
void CheckPiecewiseConstantAtVertices(Omega_h::Mesh& mesh)
{
  const auto comm = mesh.comm();
  const int nranks = comm->size();
  const auto space = MakeSpace(MakeGeometry(mesh), 0);
  const auto field = LinearField(*space);
  const auto gathered = distributed_test::GatherOwnedElementVertices(mesh);
  const auto coords = MakeQueryCoords(gathered.coords, Dim);
  const LO n = gathered.total;
  const auto reference = LocalReference(*space, field, coords, Dim);
  const auto got =
    EvaluateToHost(*space, space->GetGeometry()->Bind(coords.view), field);
  const auto again =
    EvaluateToHost(*space, space->GetGeometry()->Bind(coords.view), field);

  // the query set is the same on every rank
  std::vector<Real> all(static_cast<size_t>(nranks * n));
  MPI_Allgather(reference.data(), static_cast<int>(n),
                pcms::utility::GetMPIType(Real{}), all.data(),
                static_cast<int>(n), pcms::utility::GetMPIType(Real{}),
                comm->get_impl());
  LO not_an_element = 0;
  LO unstable = 0;
  for (LO i = 0; i < n; ++i) {
    bool found = false;
    for (int r = 0; r < nranks; ++r) {
      const Real candidate = all[static_cast<size_t>(r) * n + i];
      found = found || (candidate != NotDefinedHere &&
                        std::fabs(candidate - got(i, 0)) <= 1e-12);
    }
    not_an_element += found ? 0 : 1;
    unstable += got(i, 0) != again(i, 0) ? 1 : 0;
  }
  require(Sum(comm, not_an_element) == 0,
          "a value at a vertex is not any element's value");
  require(Sum(comm, unstable) == 0, "a repeated bind gave other values");
  if (comm->rank() == 0) {
    std::printf("%dD order 0 at vertices: element values\n", Dim);
  }
}

// FILL fills exactly the points no rank finds; ERROR throws on every rank.
template <int Dim>
void CheckOutOfBoundsPolicy(Omega_h::Mesh& mesh)
{
  const auto comm = mesh.comm();
  const auto space = MakeSpace(MakeGeometry(mesh), 1);
  const auto field = LinearField(*space);
  const auto gathered = distributed_test::GatherOwnedCentroids(mesh);
  std::vector<Real> points = gathered.coords;
  for (int d = 0; d < Dim; ++d) {
    points.push_back(-10.0);
  }
  const auto coords = MakeQueryCoords(points, Dim);
  const Real fill_value = -1234.5;
  const auto bound = space->GetGeometry()->Bind(
    coords.view,
    pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL, fill_value});
  require(bound->MissingPoints().extent(0) == 1,
          "the point outside the mesh is not the only missing point");
  const auto got = EvaluateToHost(*space, bound, field);
  LO bad = got(gathered.total, 0) == fill_value ? 0 : 1;
  for (LO i = 0; i < gathered.total; ++i) {
    bad += std::fabs(got(i, 0) - LinearAt(points, i, Dim)) > 1e-10 ? 1 : 0;
  }
  require(Sum(comm, bad) == 0, "FILL did not fill exactly the outside point");

  // only rank 0 has the outside point; every rank throws
  const auto one_rank =
    MakeQueryCoords(comm->rank() == 0 ? points : gathered.coords, Dim);
  bool threw = false;
  try {
    (void)space->GetGeometry()->Bind(one_rank.view);
  } catch (const pcms::pcms_error&) {
    threw = true;
  }
  require(threw, "ERROR did not throw on every rank");
  if (comm->rank() == 0) {
    std::printf("%dD FILL and ERROR policies: ok\n", Dim);
  }
}

// Points outside the domain within the search tolerance are found by the rank
// that holds them; farther ones by none.
template <int Dim>
void CheckBoundaryTolerance(Omega_h::Mesh& mesh)
{
  const auto comm = mesh.comm();
  const auto space = MakeSpace(MakeGeometry(mesh), 1);
  const auto field = LinearField(*space);
  const Real tolerance = pcms::SearchOptions{}.tolerance;
  // the centroids of the owned elements, moved onto the face y = 0
  auto gathered = distributed_test::GatherOwnedCentroids(mesh);
  std::vector<Real> near = gathered.coords;
  std::vector<Real> far = gathered.coords;
  for (LO i = 0; i < gathered.total; ++i) {
    near[static_cast<size_t>(i) * Dim + 1] = -0.5 * tolerance;
    far[static_cast<size_t>(i) * Dim + 1] = -1e-6;
  }
  const auto near_coords = MakeQueryCoords(near, Dim);
  const auto bound = space->GetGeometry()->Bind(near_coords.view);
  const auto got = EvaluateToHost(*space, bound, field);
  require(Sum(comm, CountWrong(got, near, Dim, 1e-9)) == 0,
          "a point within the tolerance evaluates wrongly");
  require(Sum(comm, RoutedPointCount(bound)) > 0,
          "no point within the tolerance was routed");

  const auto far_coords = MakeQueryCoords(far, Dim);
  const auto missed = space->GetGeometry()->Bind(
    far_coords.view, pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL});
  require(static_cast<LO>(missed->MissingPoints().extent(0)) == gathered.total,
          "a point beyond the tolerance was found");
  if (comm->rank() == 0) {
    std::printf("%dD boundary tolerance: ok\n", Dim);
  }
}

// The evaluator reads ghost values, which the write keeps current.
template <int Dim>
void CheckGhostsCurrentAfterWrite(Omega_h::Mesh& mesh)
{
  const auto comm = mesh.comm();
  const auto space = MakeSpace(MakeGeometry(mesh), 1);
  const auto& layout = *space->GetLayout();
  require(Sum(comm, mesh.nverts() - layout.GetNumDofHolder()) > 0,
          "mesh has no ghost DOFs");
  const auto linear = LinearField(*space);
  auto field = space->CreateFunction<Real>();
  field.SetDOFHolderData(linear.GetDOFHolderData());

  const auto gathered = distributed_test::GatherOwnedCentroids(mesh);
  const auto coords = MakeQueryCoords(gathered.coords, Dim);
  const auto evaluator =
    space->CreatePointEvaluator<Real>(space->GetGeometry()->Bind(coords.view));
  const LO wrong = Sum(
    comm, CountWrong(EvaluateToHost(*evaluator, field), gathered.coords, Dim));
  require(wrong == 0, "the evaluation read a stale ghost value");
}

// One bound points serves the spaces of the geometry, as one-shot binds do.
template <int Dim>
void CheckSharedBoundPoints(Omega_h::Mesh& mesh)
{
  const auto comm = mesh.comm();
  const auto geometry = MakeGeometry(mesh);
  const auto linear_space = MakeSpace(geometry, 1);
  const auto constant_space = MakeSpace(geometry, 0);
  const auto linear = LinearField(*linear_space);
  const auto constant = LinearField(*constant_space);
  const auto gathered = distributed_test::GatherOwnedCentroids(mesh);
  const auto coords = MakeQueryCoords(gathered.coords, Dim);

  const auto bound = geometry->Bind(coords.view);
  const auto a = EvaluateToHost(*linear_space, bound, linear);
  const auto c = EvaluateToHost(*constant_space, bound, constant);
  const auto b =
    EvaluateToHost(*linear_space, geometry->Bind(coords.view), linear);
  const auto d =
    EvaluateToHost(*constant_space, geometry->Bind(coords.view), constant);
  LO bad = 0;
  for (LO i = 0; i < gathered.total; ++i) {
    bad += a(i, 0) != b(i, 0) ? 1 : 0;
    bad += c(i, 0) != d(i, 0) ? 1 : 0;
  }
  require(Sum(comm, bad) == 0, "a shared bound points disagrees");
}

// E^T with routed points: <E^T v, u> = <v, E u> over all ranks.
template <int Dim>
void CheckTranspose(Omega_h::Mesh& mesh)
{
  const auto comm = mesh.comm();
  const auto space = MakeSpace(MakeGeometry(mesh), 1);
  const auto u = LinearField(*space);
  const auto gathered = distributed_test::GatherOwnedCentroids(mesh);
  const auto coords = MakeQueryCoords(gathered.coords, Dim);
  const auto bound = space->GetGeometry()->Bind(coords.view);
  require(Sum(comm, RoutedPointCount(bound)) > 0, "no point was routed");
  const auto evaluator = space->CreatePointEvaluator<Real>(bound);
  require(evaluator->SupportsTranspose(), "no transpose");

  const LO n = gathered.total;
  Kokkos::View<Real**, pcms::DeviceMemorySpace> v("v", n, 1);
  auto v_h = Kokkos::create_mirror_view(v);
  for (LO i = 0; i < n; ++i) {
    v_h(i, 0) = 1.0 + 0.25 * ((i + comm->rank()) % 7);
  }
  Kokkos::deep_copy(v, v_h);
  const auto eu = EvaluateToHost(*evaluator, u);
  Real lhs = 0;
  for (LO i = 0; i < n; ++i) {
    lhs += v_h(i, 0) * eu(i, 0);
  }

  auto functional = space->CreateFunction<Real>();
  evaluator->EvaluateTranspose(
    pcms::ValueView<const Real, pcms::DeviceMemorySpace>(
      evaluator->OutputBasis(functional), pcms::MakeConstRank2View(v)),
    functional);
  const auto f = functional.GetDOFHolderDataHost().GetValues();
  Real rhs = 0;
  {
    const auto u_owned = u.GetDOFHolderDataHost().GetValues();
    for (size_t j = 0; j < f.extent(0); ++j) {
      rhs += f(j, 0) * u_owned(j, 0);
    }
  }
  const Real total_lhs = SumReal(comm, lhs);
  const Real total_rhs = SumReal(comm, rhs);
  if (comm->rank() == 0) {
    std::printf("%dD transpose: <v, E u> = %.15g, <E^T v, u> = %.15g\n", Dim,
                total_lhs, total_rhs);
  }
  require(std::fabs(total_lhs - total_rhs) <= 1e-9 * std::fabs(total_lhs),
          "the transpose of a routed evaluation is not E^T");
}

// Rebind localizes the new points again, in place.
template <int Dim>
void CheckRebind(Omega_h::Mesh& mesh)
{
  const auto comm = mesh.comm();
  const auto space = MakeSpace(MakeGeometry(mesh), 1);
  const auto& geometry = space->GetGeometry();
  const auto field = LinearField(*space);
  const auto gathered = distributed_test::GatherOwnedCentroids(mesh);
  const auto coords = MakeQueryCoords(gathered.coords, Dim);
  const auto vertices = distributed_test::GatherOwnedElementVertices(mesh);
  const auto vertex_coords = MakeQueryCoords(vertices.coords, Dim);

  auto bound = geometry->Bind(coords.view);
  require(Routed(bound), "the centroids were not routed");
  const auto* first = bound.get();
  bound = geometry->Rebind(std::move(bound), vertex_coords.view);
  require(bound.get() == first, "the routed bind was not reused");
  require(Sum(comm, CountWrong(EvaluateToHost(*space, bound, field),
                               vertices.coords, Dim)) == 0,
          "a rebind evaluates wrongly");

  // from a bind of this rank's centroids, not routed
  const auto centroids =
    Omega_h::HostRead<Real>(pcms::utility::get_entity_centroids(mesh, Dim));
  const std::vector<Real> mine(centroids.data(),
                               centroids.data() + centroids.size());
  const auto mine_coords = MakeQueryCoords(mine, Dim);
  auto local = geometry->Bind(mine_coords.view);
  require(!Routed(local), "this rank's centroids were routed");
  const auto* unrouted = local.get();
  local = geometry->Rebind(std::move(local), coords.view);
  require(local.get() == unrouted, "the bind was not reused");
  require(Sum(comm, RoutedPointCount(local)) > 0,
          "the rebind of an unrouted bind was not routed");
  require(Sum(comm, CountWrong(EvaluateToHost(*space, local, field),
                               gathered.coords, Dim)) == 0,
          "the rebind of an unrouted bind evaluates wrongly");
  if (comm->rank() == 0) {
    std::printf("%dD rebind: ok\n", Dim);
  }
}

// An interpolator between spaces of the same geometry binds locally.
template <int Dim>
void CheckInterpolatorOnOneGeometry(Omega_h::Mesh& mesh)
{
  const auto comm = mesh.comm();
  const auto geometry = MakeGeometry(mesh);
  const auto source_space = MakeSpace(geometry, 1);
  const auto target_space = MakeSpace(geometry, 0);
  const auto source = LinearField(*source_space);
  auto target = target_space->CreateFunction<Real>();
  pcms::CreateInterpolator<Real>(source_space, target_space)
    ->Apply(source, target);
  const auto expected = LinearField(*target_space);
  const auto got = target.GetDOFHolderDataHost().GetValues();
  const auto want = expected.GetDOFHolderDataHost().GetValues();
  LO bad = 0;
  for (size_t i = 0; i < got.extent(0); ++i) {
    bad += std::fabs(got(i, 0) - want(i, 0)) > 1e-10 ? 1 : 0;
  }
  require(Sum(comm, bad) == 0, "the interpolation on one geometry is wrong");
}

// Scales source points into the unit box: x = s / 2.
template <int Dim>
struct Halve
{
  KOKKOS_FUNCTION void operator()(
    const Kokkos::Array<Real, Dim>& s, Kokkos::Array<Real, Dim>& x,
    Kokkos::Array<Real, static_cast<size_t>(Dim) * Dim>& j) const
  {
    for (int a = 0; a < Dim; ++a) {
      x[a] = 0.5 * s[a];
      for (int b = 0; b < Dim; ++b) {
        j[Dim * a + b] = a == b ? 0.5 : 0.0;
      }
    }
  }
};

// A mapped space over the partitioned mesh routes through its leaf.
template <int Dim>
void CheckMappedSpace(Omega_h::Mesh& mesh)
{
  const auto comm = mesh.comm();
  const auto space = MakeSpace(MakeGeometry(mesh), 1);
  const auto field = LinearField(*space);
  const auto source_system = pcms::csys::CreateCartesian(Dim);
  const auto mapped = pcms::CreateMappedSpace(
    space, pcms::CreateCoordinateMap<Dim, Dim>(
             source_system, space->GetCoordinateSystem(), Halve<Dim>{}));
  const auto gathered = distributed_test::GatherOwnedCentroids(mesh);
  std::vector<Real> doubled = gathered.coords;
  for (auto& x : doubled) {
    x *= 2.0;
  }
  const auto coords = MakeQueryCoords(doubled, Dim);
  const auto bound =
    mapped->GetGeometry()->Bind(pcms::CoordinateView<pcms::DeviceMemorySpace>(
      source_system, pcms::MakeConstRank2View(coords.storage)));
  require(Sum(comm, RoutedPointCount(bound)) > 0,
          "no point of the mapped space was routed");
  require(Sum(comm, CountWrong(EvaluateToHost(*mapped, bound, field),
                               gathered.coords, Dim)) == 0,
          "the mapped space evaluates wrongly");
  if (comm->rank() == 0) {
    std::printf("%dD mapped space: ok\n", Dim);
  }
}

// A mesh on some ranks only: the others route every point, which is found.
// (The field backends do not support ranks without elements yet, so only the
// binds are checked.)
void CheckEmptyRanks(Omega_h::Library& library)
{
  const auto world = library.world();
  const int parts = world->size() / 2;
  auto mesh = distributed_test::BuildSquareOnSomeRanks(library, 12, parts);
  require((mesh.nelems() == 0) == (world->rank() >= parts),
          "the mesh is not on the first ranks only");
  const auto geometry = MakeGeometry(mesh);
  const auto gathered = distributed_test::GatherOwnedCentroids(mesh);
  std::vector<Real> points = gathered.coords;
  points.push_back(2.0);
  points.push_back(0.5);
  const auto coords = MakeQueryCoords(points, 2);
  const auto bound = geometry->Bind(
    coords.view, pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL});
  if (world->rank() >= parts) {
    require(RoutedPointCount(bound) == gathered.total,
            "an empty rank did not route every point");
  }
  const auto missing = Kokkos::create_mirror_view_and_copy(
    pcms::HostMemorySpace{}, bound->MissingPoints());
  require(missing.extent(0) == 1 && missing(0) == gathered.total,
          "not exactly the point outside the mesh is missing");
  if (world->rank() == 0) {
    std::printf("2D mesh on %d of %d ranks: ok\n", parts, world->size());
  }
}

template <int Dim>
void RunAll(Omega_h::Library& library)
{
  auto mesh = distributed_test::BuildGhostedBox<Dim>(library.world());
  CheckAgreesWithLocal<Dim>(mesh, 1, pcms::LagrangeBackend::OmegaH);
  if constexpr (Dim == 2) {
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
    CheckAgreesWithLocal<Dim>(mesh, 2, pcms::LagrangeBackend::MeshFields);
#endif
    CheckAgreesWithLocal<Dim>(mesh, 0, pcms::LagrangeBackend::OmegaH);
    CheckPiecewiseConstantAtVertices<Dim>(mesh);
  }
  CheckLocalPointsStayLocal<Dim>(mesh);
  CheckOutOfBoundsPolicy<Dim>(mesh);
  CheckBoundaryTolerance<Dim>(mesh);
  CheckGhostsCurrentAfterWrite<Dim>(mesh);
  CheckSharedBoundPoints<Dim>(mesh);
  CheckTranspose<Dim>(mesh);
  CheckRebind<Dim>(mesh);
  CheckInterpolatorOnOneGeometry<Dim>(mesh);
  CheckMappedSpace<Dim>(mesh);
  if constexpr (Dim == 2) {
    CheckEmptyRanks(library);
  }
}

} // namespace

int main(int argc, char** argv)
{
  try {
    MPI_Init(&argc, &argv);
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    {
      Omega_h::Library library(&argc, &argv);
      require(library.world()->size() >= 2,
              "test requires at least 2 MPI ranks");
      RunAll<2>(library);
      RunAll<3>(library);
      if (library.world()->rank() == 0) {
        std::printf("distributed evaluation test passed\n");
      }
    }
    MPI_Finalize();
    return 0;
  } catch (const std::exception& e) {
    distributed_test::AbortAllRanks(e.what());
  } catch (...) {
    distributed_test::AbortAllRanks("unknown exception");
  }
}
