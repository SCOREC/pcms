// hello-field: the smallest end-to-end program with PCMS.
//
// PCMS describes a field in three layers:
//
//   - a geometry: entities (cells, vertices, points) with coordinates in a
//     coordinate system, and a search that locates points among them;
//   - a function space on the geometry: which functions it holds and where
//     their degrees of freedom (DOFs) live, the DOF holders;
//   - a Function: one member of the space, with values at its DOF holders.
//
// This program builds a linear Lagrange space on a uniform grid of the unit
// square, sets a function from a closed form, evaluates it at a few points
// and checks the values against the closed form. main.py next to this file is
// the same program in Python.

#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/field/query_points.hpp>
#include <pcms/field/value_array.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/scope_guard.hpp>

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>

namespace
{

using pcms::Real;

constexpr int NumPoints = 5;

// Linear interpolation on cells of width h = 1/16 is accurate to
// h^2 (|u_xx| + |u_yy|) / 8 < 1e-2 for the function below.
constexpr Real Tolerance = 1e-2;

bool Run()
{
  // ## The geometry
  //
  // Every geometry has a coordinate system, which says what its coordinates
  // mean. A uniform grid is given by its lower-left corner, its edge lengths
  // and its number of cells along each axis.
  const auto cartesian = pcms::csys::CreateCartesian(2);
  const pcms::UniformGrid<2> grid{
    .edge_length = {1.0, 1.0}, .bot_left = {0.0, 0.0}, .divisions = {16, 16}};
  const auto geometry = pcms::uniform_grid::CreateGeometry(grid, cartesian);

  // ## The space and a function in it
  //
  // Linear (order 1) Lagrange functions with one component: the DOF holders
  // are the grid's vertices.
  const auto space = pcms::CreateLagrangeSpace(geometry, 1, 1);
  auto u = space->CreateFunction<Real>("u");

  // ## A closed form
  //
  // A closed form is a functor PCMS calls on the device, one point at a
  // time: x(d) is coordinate d of the point, in the coordinate system of the
  // function it is transferred to. Interpolate sets u's values at its DOF
  // holders to the closed form's.
  const auto exact = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return Kokkos::sin(Kokkos::numbers::pi * x(0)) *
           Kokkos::cos(Kokkos::numbers::pi * x(1));
  };
  pcms::Interpolate(exact, u);

  // ## Evaluate at points
  //
  // Points are passed as a CoordinateView: an (n, dim) array in device
  // memory, tagged with its coordinate system. Evaluate locates them on u's
  // geometry and returns u's values there, with the basis they are in.
  Kokkos::View<Real**, pcms::DeviceMemorySpace> points("points", NumPoints, 2);
  Kokkos::parallel_for(
    NumPoints, KOKKOS_LAMBDA(int i) {
      const Real s = (i + 0.5) / NumPoints;
      points(i, 0) = s;
      points(i, 1) = 1.0 - s * s;
    });
  const pcms::CoordinateView<pcms::DeviceMemorySpace> at(
    cartesian, pcms::MakeConstRank2View(points));
  const auto values = pcms::CopyToHost(pcms::Evaluate(u, at));

  // The closed form is a Function too, of an analytic space: it evaluates at
  // the same points the same way, which gives the reference values.
  const auto reference = pcms::CopyToHost(
    pcms::Evaluate(pcms::CreateAnalyticFunction(exact, cartesian), at));

  const auto host_points =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), points);
  Real max_error = 0.0;
  std::printf("       x       y        u    exact\n");
  for (int i = 0; i < NumPoints; ++i) {
    const Real v = values.GetValues()(i, 0);
    const Real e = reference.GetValues()(i, 0);
    std::printf("  %6.3f  %6.3f  %7.4f  %7.4f\n", host_points(i, 0),
                host_points(i, 1), v, e);
    max_error = std::fmax(max_error, std::fabs(v - e));
  }

  // ## The error over the whole square
  //
  // L2NormDifference integrates |u - exact|^2 with the quadrature of u's
  // space.
  const Real l2_error = pcms::L2NormDifference(u, exact);
  std::printf("max error at the points %.2e, L2 error %.2e\n", max_error,
              l2_error);
  return max_error < Tolerance && l2_error < Tolerance;
}

} // namespace

int main(int argc, char** argv)
{
  // ScopeGuard starts what PCMS needs (MPI, Kokkos and, when PCMS has it,
  // PETSc) and finalizes it at the end of the scope.
  const pcms::ScopeGuard guard(argc, argv);
  try {
    if (!Run()) {
      std::fprintf(stderr, "FAILED: error above tolerance\n");
      return EXIT_FAILURE;
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
