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
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/detail/arrays.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/types.hpp"

#include <cmath>
#include <cstdio>
#include <memory>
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
// The intersection of two different partitioned meshes of the unit square:
// each rank gathers the source elements its owned target elements overlap,
// so the weights over all ranks sum to the area of the square.
void check_intersection_of_different_meshes(
  const std::shared_ptr<const pcms::Geometry>& source,
  const std::shared_ptr<const pcms::Geometry>& target)
{
  const auto quadrature =
    pcms::omega_h::CreateIntersectionQuadrature(source, target, 2);
  const auto weights = quadrature.weights;
  double local = 0.0;
  Kokkos::parallel_reduce(
    "check_intersection_of_different_meshes", weights.extent(0),
    KOKKOS_LAMBDA(size_t i, double& sum) { sum += weights(i); }, local);
  double area = 0.0;
  MPI_Allreduce(&local, &area, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  require(std::fabs(area - 1.0) < 1.0e-12,
          "the intersection of two different partitioned meshes does not "
          "cover the square");
  require(quadrature.other.entities.extent(0) == 0,
          "the intersection of two different partitioned meshes names the "
          "cells of the gathered copy");
}
#endif
} // namespace

int main(int argc, char** argv)
{
  try {
    MPI_Init(&argc, &argv);
    {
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
      check_intersection_of_different_meshes(geometry, partitioned_geometry);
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
