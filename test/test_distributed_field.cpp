#include <mpi.h>

#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>

#include "distributed_test_utils.hpp"
#include "pcms/utility/coordinate_systems/cartesian.hpp"
#include "pcms/backends/omega_h/omega_h_geometry.hpp"
#include "pcms/backends/omega_h/omega_h.hpp"
#include "pcms/field/detail/field_ops.hpp"
#include "pcms/field/function_spaces.hpp"
#include "pcms/field/out_of_bounds_policy.hpp"
#include "pcms/transfer/l2_inner_product.hpp"
#include "pcms/transfer/omega_h_intersection_quadrature.hpp"
#include "pcms/transfer/projection.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/detail/arrays.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/scope_guard.hpp"
#include "pcms/utility/types.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

namespace pcms
{
using omega_h::CreateGeometry;
} // namespace pcms

using pcms::LO;
using pcms::Real;

namespace
{
constexpr Real kFillValue = -2.0e30;

// Sentinel used to pre-fill the evaluation buffer. It is deliberately different
// from kFillValue: the FILL policy writes kFillValue into every point that
// localization rejects, so if the buffer were pre-filled with the same value, a
// point the evaluator never wrote and a point it rejected would be
// indistinguishable. With a distinct sentinel the three outcomes separate:
//   kUnresolved -> the evaluator never wrote this point (kernel/copy did not
//   run) kFillValue  -> localization rejected this point and the FILL policy
//   wrote it anything else -> a real interpolated value
constexpr Real kUnresolved = -3.0e30;

KOKKOS_INLINE_FUNCTION Real linear_f(Real x, Real y)
{
  return x + 2.0 * y;
}

template <typename CoordView>
Kokkos::View<Real**, pcms::HostMemorySpace> copy_coordinates_to_host(
  const CoordView& coordinates, LO n, int dim)
{
  using layout = std::conditional_t<
    std::is_same_v<typename CoordView::layout_type, Kokkos::layout_left>,
    Kokkos::LayoutLeft, Kokkos::LayoutRight>;
  Kokkos::View<const Real**, layout, pcms::DeviceMemorySpace,
               Kokkos::MemoryUnmanaged>
    device_coordinates(coordinates.data_handle(), n, dim);
  Kokkos::View<Real**, pcms::HostMemorySpace> host_coordinates("coordinates", n,
                                                               dim);
  pcms::DeepCopyMismatchLayouts(host_coordinates, device_coordinates);
  return host_coordinates;
}

struct DeviceCoordinates
{
  Kokkos::View<Real**, pcms::DeviceMemorySpace> storage;
  pcms::CoordinateView<pcms::DeviceMemorySpace> coordinate_view;
};

DeviceCoordinates make_device_coordinates(const std::vector<Real>& points)
{
  const LO n = static_cast<LO>(points.size() / 2);
  Kokkos::View<Real**, pcms::DeviceMemorySpace> storage("coordinates", n, 2);
  Kokkos::View<Real**, pcms::HostMemorySpace> host("coordinates", n, 2);
  for (LO i = 0; i < n; ++i) {
    host(i, 0) = points[static_cast<size_t>(i) * 2];
    host(i, 1) = points[static_cast<size_t>(i) * 2 + 1];
  }
  pcms::DeepCopyMismatchLayouts(storage, host);
  return {storage,
          {pcms::detail::DeferredCartesian(), pcms::MakeRank2View(storage)}};
}

void require(bool condition, const char* message)
{
  if (!condition) {
    int rank = -1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::fprintf(stderr, "[rank %d] %s\n", rank, message);
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
}

// Every DOF holder, owned and ghost, holds scale * linear_f + shift
void check_values_with_ghosts(Omega_h::Mesh& mesh,
                              const pcms::Function<Real>& field, Real scale,
                              Real shift, const char* message)
{
  const auto mesh_coords = Omega_h::HostRead<Real>(mesh.coords());
  const auto data = distributed_test::ValuesWithGhostsHost(field);
  for (LO i = 0; i < mesh.nverts(); ++i) {
    const Real x = mesh_coords[i * mesh.dim()];
    const Real y = mesh_coords[i * mesh.dim() + 1];
    require(std::fabs(data(i, 0) - (scale * linear_f(x, y) + shift)) < 1.0e-12,
            message);
  }
}

void check_distributed_evaluation(Omega_h::Mesh& mesh,
                                  const pcms::FunctionSpace& space)
{
  const auto& layout = *space.GetLayout();
  // Order-1 layout: the DOF holders with ghosts are the mesh vertices.
  const LO n_local = mesh.nverts();
  int rank = -1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  require(n_local > layout.GetNumDofHolder(),
          "ghosted mesh did not create ghost DOF holders");

  const LO n_owned = layout.GetNumDofHolder();
  auto owned_coords = copy_coordinates_to_host(
    layout.GetDOFHolderCoordinates().GetValues(), n_owned, mesh.dim());
  // linear_f + shift at the owned DOF holders
  const auto owned_values = [&](Real shift) {
    Kokkos::View<Real**, pcms::HostMemorySpace> values("values", n_owned, 1);
    for (LO o = 0; o < n_owned; ++o) {
      values(o, 0) = linear_f(owned_coords(o, 0), owned_coords(o, 1)) + shift;
    }
    return values;
  };

  // Every write of the owned values brings the ghosts up to date.
  auto field = space.CreateFunction<Real>();
  const auto host = owned_values(3.0);
  field.SetDOFHolderDataUncheckedHost(pcms::MakeConstRank2View(host));
  check_values_with_ghosts(mesh, field, 1.0, 3.0,
                           "SetDOFHolderDataUncheckedHost left a ghost stale");
  Kokkos::View<Real**, pcms::DeviceMemorySpace> device("device", n_owned, 1);
  pcms::detail::CopyHostRank2ViewToDeviceView(
    device, pcms::MakeConstRank2View(owned_values(2.0)));
  field.SetDOFHolderDataUnchecked(pcms::MakeConstRank2View(device));
  check_values_with_ghosts(mesh, field, 1.0, 2.0,
                           "SetDOFHolderDataUnchecked left a ghost stale");
  pcms::detail::CopyHostRank2ViewToDeviceView(
    device, pcms::MakeConstRank2View(owned_values(1.0)));
  field.SetDOFHolderData(
    distributed_test::TagLike(field, pcms::MakeConstRank2View(device)));
  check_values_with_ghosts(mesh, field, 1.0, 1.0,
                           "SetDOFHolderData left a ghost stale");
  field.SetDOFHolderDataHost(distributed_test::TagLike(
    field, pcms::MakeConstRank2View(owned_values(0))));
  check_values_with_ghosts(mesh, field, 1.0, 0.0,
                           "SetDOFHolderDataHost left a ghost stale");

  const LO n_elements = mesh.nents(mesh.dim());
  const int vertices_per_element = mesh.dim() + 1;
  auto element_vertices = Omega_h::HostRead<LO>(mesh.ask_elem_verts());
  auto mesh_coordinates = Omega_h::HostRead<Real>(mesh.coords());
  std::vector<Real> points(static_cast<size_t>(n_elements) * mesh.dim());
  for (LO element = 0; element < n_elements; ++element) {
    for (int dim = 0; dim < mesh.dim(); ++dim) {
      Real centroid = 0.0;
      for (int vertex = 0; vertex < vertices_per_element; ++vertex) {
        const LO vertex_id =
          element_vertices[element * vertices_per_element + vertex];
        centroid += mesh_coordinates[vertex_id * mesh.dim() + dim];
      }
      points[static_cast<size_t>(element) * mesh.dim() + dim] =
        centroid / vertices_per_element;
    }
  }
  auto device_coords = make_device_coordinates(points);
  auto evaluator = space.CreatePointEvaluator<Real>(space.GetGeometry()->Bind(
    device_coords.coordinate_view,
    pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL, kFillValue}));

  const LO n_points = n_elements;
  Kokkos::View<Real**, pcms::DeviceMemorySpace> result("result", n_points, 1);
  Kokkos::deep_copy(result, kUnresolved);
  evaluator->Evaluate(field, distributed_test::TagLike(field, result));
  auto result_host =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), result);

  // A point still holding kUnresolved was never written by the evaluator (the
  // evaluation kernels and/or the device-to-host copy produced nothing); a
  // point holding kFillValue was written by the FILL policy, i.e. localization
  // rejected it. They are counted separately because the causes differ.
  LO n_unlocalized = 0;
  LO n_untouched = 0;
  LO first_unlocalized = -1;
  LO first_untouched = -1;
  for (LO i = 0; i < n_points; ++i) {
    const Real value = result_host(i, 0);
    if (value == kUnresolved) {
      ++n_untouched;
      if (first_untouched < 0) {
        first_untouched = i;
      }
      continue;
    }
    if (value == kFillValue) {
      ++n_unlocalized;
      if (first_unlocalized < 0) {
        first_unlocalized = i;
      }
      continue;
    }
    const size_t offset = static_cast<size_t>(i) * 2;
    const Real expected = linear_f(points[offset], points[offset + 1]);
    require(std::fabs(value - expected) < 1.0e-12,
            "distributed evaluation returned the wrong value");
  }

  if (n_untouched != 0) {
    std::fprintf(stderr,
                 "[rank %d] %lld/%lld element centroid results were never "
                 "written by the evaluator (still at the pre-fill sentinel "
                 "%.17g, first index %lld): evaluation/copy failure, not a "
                 "localization failure\n",
                 rank, static_cast<long long>(n_untouched),
                 static_cast<long long>(n_points),
                 static_cast<double>(kUnresolved),
                 static_cast<long long>(first_untouched));
  }

  if (n_unlocalized != 0) {
    const size_t offset = static_cast<size_t>(first_unlocalized) * 2;
    std::fprintf(stderr,
                 "[rank %d] %lld/%lld element centroids were not localized "
                 "(first index %lld at point=(%.17g, %.17g))\n",
                 rank, static_cast<long long>(n_unlocalized),
                 static_cast<long long>(n_points),
                 static_cast<long long>(first_unlocalized),
                 static_cast<double>(points[offset]),
                 static_cast<double>(points[offset + 1]));
  }

  // Distinct messages so the failure class is obvious from the abort line
  // alone.
  require(n_unlocalized == 0, "local element centroid was not localized");
  require(n_untouched == 0,
          "element centroid evaluation result was never written");

  // The coefficient operations also leave the ghosts current.
  auto z = space.CreateFunction<Real>();
  pcms::detail::Const(Real(5.0), z);
  check_values_with_ghosts(mesh, z, 0.0, 5.0, "Const left a ghost stale");
  pcms::detail::Scale(Real(2.0), field, z);
  check_values_with_ghosts(mesh, z, 2.0, 0.0, "Scale left a ghost stale");
  pcms::detail::LinearSum(Real(3.0), field, Real(-1.0), z, z);
  check_values_with_ghosts(mesh, z, 1.0, 0.0, "LinearSum left a ghost stale");
  auto two = space.CreateFunction<Real>();
  pcms::detail::Const(Real(2.0), two);
  pcms::detail::Div(field, two, z);
  check_values_with_ghosts(mesh, z, 0.5, 0.0, "Div left a ghost stale");
}

// Ensure that the reductions of fields on a distributed n x n unit square sum
// over the ranks, each element once
void check_reductions(const std::shared_ptr<const pcms::FunctionSpace>& space,
                      int n)
{
  const auto& layout = *space->GetLayout();
  require(layout.IsDistributed(), "the layout is not distributed");
  const auto exact = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return 1.0 + linear_f(x(0), x(1));
  };
  auto u = space->CreateFunction<Real>();
  pcms::Interpolate(exact, u);
  Real dot = 0.0;
  for (int i = 0; i <= n; ++i) {
    for (int j = 0; j <= n; ++j) {
      const Real v = 1.0 + linear_f(Real(i) / n, Real(j) / n);
      dot += v * v;
    }
  }
  require(std::fabs(pcms::detail::DotProd(u, u) - dot) < 1.0e-12 * dot,
          "DotProd is not the sum over the ranks");

#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
  // the integrals of 1 + x + 2y and of its square on the unit square
  const pcms::L2Integral integral(space);
  require(std::fabs(integral.Apply(u) - 2.5) < 1.0e-12,
          "L2Integral::Apply is not the sum over the ranks");
  require(std::fabs(integral.Inner(u, u) - 20.0 / 3.0) < 1.0e-12,
          "L2Integral::Inner is not the sum over the ranks");
  require(std::fabs(integral.Norm(u) - std::sqrt(20.0 / 3.0)) < 1.0e-12,
          "L2Integral::Norm is not the sum over the ranks");
  require(integral.NormDifference(u, u) == 0.0,
          "L2Integral::NormDifference(u, u) != 0");
  const auto geometry = space->GetGeometry();
  const pcms::L2Integral intersection(
    space, nullptr,
    pcms::omega_h::CreateIntersectionQuadrature(geometry, geometry, 2));
  require(std::fabs(intersection.Apply(u) - 2.5) < 1.0e-12,
          "the intersection rule is not the sum over the ranks");
#endif
}

#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
// a linear function: 1 + x + 2y (+ 3z)
KOKKOS_INLINE_FUNCTION Real Linear(const pcms::AnalyticPoint& x, int dim)
{
  Real value = 1.0;
  for (int d = 0; d < dim; ++d) {
    value += (d + 1) * x(d);
  }
  return value;
}

// its integral over the unit square or cube
Real LinearIntegral(int dim)
{
  return dim == 2 ? 2.5 : 4.0;
}

// a function no polynomial space holds
KOKKOS_INLINE_FUNCTION Real Curved(const pcms::AnalyticPoint& x, int dim)
{
  Real value = 1.0;
  for (int d = 0; d < dim; ++d) {
    value *= Kokkos::sin((2.0 + d) * x(d) + 0.5);
  }
  return value;
}

// A box of n divisions per axis, partitioned over the ranks with `ghosts`
// ghost layers, and the same box whole on every rank.
class TestBox
{
public:
  TestBox(Omega_h::Library& library, int dim, Real width, int n, int ghosts = 0)
    : partitioned_(Build(library.world(), dim, width, n)),
      whole_(Build(library.self(), dim, width, n)),
      n_(n)
  {
    if (ghosts > 0) {
      partitioned_.set_parting(OMEGA_H_GHOSTED, ghosts, false);
    }
    partitioned_geometry_ = pcms::omega_h::CreateGeometry(
      partitioned_, pcms::detail::DeferredCartesian());
    whole_geometry_ =
      pcms::omega_h::CreateGeometry(whole_, pcms::detail::DeferredCartesian());
  }
  // the geometries refer to the meshes
  TestBox(const TestBox&) = delete;
  TestBox& operator=(const TestBox&) = delete;

  [[nodiscard]] const std::shared_ptr<const pcms::Geometry>& Partitioned() const
  {
    return partitioned_geometry_;
  }
  [[nodiscard]] const std::shared_ptr<const pcms::Geometry>& Whole() const
  {
    return whole_geometry_;
  }
  [[nodiscard]] int Divisions() const { return n_; }

private:
  static Omega_h::Mesh Build(const Omega_h::CommPtr& comm, int dim, Real width,
                             int n)
  {
    return Omega_h::build_box(comm, OMEGA_H_SIMPLEX, width, 1.0,
                              dim == 3 ? 1.0 : 0.0, n, n, dim == 3 ? n : 0,
                              false);
  }

  Omega_h::Mesh partitioned_;
  Omega_h::Mesh whole_;
  int n_;
  std::shared_ptr<const pcms::Geometry> partitioned_geometry_;
  std::shared_ptr<const pcms::Geometry> whole_geometry_;
};

std::shared_ptr<const pcms::FunctionSpace> P1(
  const std::shared_ptr<const pcms::Geometry>& geometry)
{
  return pcms::CreateLagrangeSpace(
    geometry, 1, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
}

// values by the position of their vertex on a lattice
using Values = std::map<std::array<int, 3>, Real>;

// Copies rank 0's `values` to every rank.
void Broadcast(Values& values)
{
  std::vector<std::array<int, 3>> positions;
  std::vector<Real> reals;
  for (const auto& [position, value] : values) {
    positions.push_back(position);
    reals.push_back(value);
  }
  int count = static_cast<int>(reals.size());
  MPI_Bcast(&count, 1, MPI_INT, 0, MPI_COMM_WORLD);
  positions.resize(static_cast<size_t>(count));
  reals.resize(static_cast<size_t>(count));
  MPI_Bcast(positions.data(), 3 * count, MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(reals.data(), count, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  for (size_t i = 0; i < reals.size(); ++i) {
    values[positions[i]] = reals[i];
  }
}

// The intersection projection of `f`, interpolated on `source`, onto `target`:
// its value at each vertex this rank owns, by the vertex's position on the
// target's lattice of `n` divisions of the unit square or cube.
template <typename F>
Values ProjectedValues(const std::shared_ptr<const pcms::Geometry>& source,
                       const std::shared_ptr<const pcms::Geometry>& target,
                       const F& f, int n)
{
  const auto source_space = P1(source);
  const auto target_space = P1(target);
  auto u = source_space->template CreateFunction<Real>();
  pcms::Interpolate(f, u);
  auto projected = target_space->template CreateFunction<Real>();
  pcms::CreateProjection(source_space, target_space,
                         {.integration = pcms::Intersection{}})
    ->Apply(u, projected);
  const auto points =
    target_space->GetLayout()->GetDOFHolderCoordinates().GetValues();
  const auto num_points = static_cast<LO>(points.extent(0));
  const auto dim = static_cast<int>(points.extent(1));
  Kokkos::View<Real* [3], pcms::DeviceMemorySpace> copy("points", num_points);
  Kokkos::parallel_for(
    "points", num_points, KOKKOS_LAMBDA(const LO i) {
      for (int d = 0; d < dim; ++d) {
        copy(i, d) = points(i, d);
      }
    });
  const auto points_h =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace{}, copy);
  const auto values = projected.GetDOFHolderDataHost().GetValues();
  Values by_position;
  for (LO i = 0; i < num_points; ++i) {
    std::array<int, 3> position{};
    for (int d = 0; d < dim; ++d) {
      position[d] = static_cast<int>(std::lround(points_h(i, d) * n));
    }
    by_position[position] = values(i, 0);
  }
  return by_position;
}

// The projection between the partitioned meshes has the values of the one
// between the whole meshes.
void CheckAgainstSerial(const std::string& what, const TestBox& source,
                        const TestBox& target, int dim)
{
  const auto curved = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return Curved(x, dim);
  };
  const int n = target.Divisions();
  const auto distributed =
    ProjectedValues(source.Partitioned(), target.Partitioned(), curved, n);
  // rank 0 projects in serial for every rank
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  auto serial = rank == 0
                  ? ProjectedValues(source.Whole(), target.Whole(), curved, n)
                  : Values{};
  Broadcast(serial);
  Real difference = 0.0;
  Real largest = 0.0;
  bool found = true;
  for (const auto& [position, value] : distributed) {
    const auto match = serial.find(position);
    if (match == serial.end()) {
      found = false;
      continue;
    }
    difference = std::max(difference, std::fabs(value - match->second));
    largest = std::max(largest, std::fabs(match->second));
  }
  const auto owned_here = static_cast<LO>(distributed.size());
  LO owned = 0;
  MPI_Allreduce(&owned_here, &owned, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &difference, 1, MPI_DOUBLE, MPI_MAX,
                MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &largest, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  if (rank == 0) {
    std::printf("%s: largest difference from serial %.2e of %.2e\n",
                what.c_str(), difference, largest);
  }
  require(found && owned == static_cast<LO>(serial.size()),
          ("the projections have different vertices: " + what).c_str());
  require(largest > 0.1 && difference < 1.0e-9,
          ("the projection differs from the serial one: " + what).c_str());
}

// the sum of the weights over the ranks
Real Measure(const pcms::Quadrature& quadrature)
{
  const auto weights = Kokkos::create_mirror_view_and_copy(
    pcms::HostMemorySpace{}, quadrature.weights);
  Real local = 0.0;
  for (size_t i = 0; i < weights.extent(0); ++i) {
    local += weights(i);
  }
  Real total = 0.0;
  MPI_Allreduce(&local, &total, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return total;
}

// Checks the intersection of `source` and `target` (unit square or cube):
// the weights sum to `overlap` and the projection of a curved function is the
// serial one; if the source covers the target, the projection reproduces a
// linear function and keeps its integral.
void Check(const std::string& name, const TestBox& source_box,
           const TestBox& target_box, int dim, Real overlap)
{
  const auto& source = source_box.Partitioned();
  const auto& target = target_box.Partitioned();
  const std::string what = name + " (" + std::to_string(dim) + "D)";
  const auto quadrature =
    pcms::omega_h::CreateIntersectionQuadrature(source, target, 2);
  require(
    std::fabs(Measure(quadrature) - overlap) < 1.0e-12,
    ("the intersection weights do not sum to the overlap: " + what).c_str());
  CheckAgainstSerial(what, source_box, target_box, dim);
  if (overlap < 1.0) {
    return;
  }
  const auto source_space = P1(source);
  const auto target_space = P1(target);
  const auto exact = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return Linear(x, dim);
  };
  auto u = source_space->CreateFunction<Real>();
  pcms::Interpolate(exact, u);
  auto expected = target_space->CreateFunction<Real>();
  pcms::Interpolate(exact, expected);
  auto projected = target_space->CreateFunction<Real>();
  pcms::CreateProjection(source_space, target_space,
                         {.integration = pcms::Intersection{}})
    ->Apply(u, projected);
  const pcms::L2Integral integral(target_space);
  require(
    integral.NormDifference(projected, expected) < 1.0e-10,
    ("the projection does not reproduce a linear function: " + what).c_str());
  require(std::fabs(integral.Apply(projected) - LinearIntegral(dim)) < 1.0e-10,
          ("the projection does not keep the integral: " + what).c_str());
}

// The intersection of two meshes partitioned differently over the same ranks:
// CreateIntersectionQuadrature gathers, on each rank, a copy of the source
// elements that overlap its part of the target. Checks, in `dim` dimensions,
// that the weights sum to the measure of the overlap, that the projection of a
// curved function has the values of the same projection in serial, and that the
// projection reproduces a linear function and keeps its integral, for sources
// of another resolution, a coarse source, a one-cell source, a ghosted source
// and a source that covers only part of the target.
void check_intersection_of_partitioned_meshes(Omega_h::Library& library,
                                              int dim)
{
  const int size = library.world()->size();
  const int n = dim == 2 ? 4 * size : 2 * size;
  const TestBox target(library, dim, 1.0, n);
  const TestBox ghosted_target(library, dim, 1.0, n, 1);

  // another resolution, so another partition
  const TestBox finer(library, dim, 1.0, n + 3);
  Check("finer source", finer, target, dim, 1.0);
  Check("finer source, ghosted target", finer, ghosted_target, dim, 1.0);

  // elements that span the parts of several ranks
  const TestBox coarse(library, dim, 1.0, 2);
  Check("coarse source", coarse, target, dim, 1.0);

  // so few source elements that some ranks hold no source centroid; only
  // with an element per rank, since an empty rank breaks Omega_h's set_tag
  if ((dim == 2 ? 2 : 6) >= size) {
    const TestBox single(library, dim, 1.0, 1);
    Check("one-cell source", single, target, dim, 1.0);
  }

  // a source with ghosts of its own
  const TestBox ghosted(library, dim, 1.0, n + 1, 1);
  Check("ghosted source", ghosted, target, dim, 1.0);

  // a source over half of the target
  const TestBox half(library, dim, 0.5, n + 1);
  Check("source over half the target", half, target, dim, 0.5);
}
#endif
} // namespace

int main(int argc, char** argv)
{
  try {
    MPI_Init(&argc, &argv);
    {
      // PETSc, for the solves of the serial projections
      const pcms::ScopeGuard guard(argc, argv);
      Omega_h::Library library(&argc, &argv);
      auto world = library.world();
      require(world->size() >= 2, "test requires at least 2 MPI ranks");

      const int n = 4 * world->size();
      auto mesh = Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0, n,
                                     n, 0, false);
      mesh.set_parting(OMEGA_H_GHOSTED, 1, false);
      auto geometry =
        pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
      auto space = pcms::CreateLagrangeSpace(
        geometry, 1, 1,
        pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});

      check_distributed_evaluation(mesh, *space);
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
      check_distributed_evaluation(
        mesh,
        *pcms::CreateLagrangeSpace(
          geometry, 1, 1,
          pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::MeshFields}));
#endif
      check_reductions(space, n);

      auto partitioned = Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0,
                                            0.0, n, n, 0, false);
      const auto partitioned_geometry =
        pcms::CreateGeometry(partitioned, pcms::detail::DeferredCartesian());
      check_reductions(
        pcms::CreateLagrangeSpace(
          partitioned_geometry, 1, 1,
          pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH}),
        n);
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
      check_intersection_of_partitioned_meshes(library, 2);
      check_intersection_of_partitioned_meshes(library, 3);
#endif
      if (world->rank() == 0) {
        std::printf("distributed field test passed\n");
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
