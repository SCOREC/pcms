// coordinate-systems: one function, two coordinate systems.
//
// Every geometry has a coordinate system, and the points of a transfer are
// in the coordinate system of the target. A field stored in cylindrical
// coordinates (R, theta, Z) reaches a target in Cartesian coordinates
// (x, y, z) through a mapped space: the source space seen from Cartesian
// points, which a coordinate map carries to (R, theta, Z) first.
//
// The function is a rotating temperature,
//
//   T = R^2 cos(2 (theta - t)) + Z = (x^2 - y^2) cos 2t + 2 x y sin 2t + z,
//
// written once in each system. The program shows that the two closed forms
// are the same function, then in a time loop sets T on a cylindrical grid
// and transfers it to a Cartesian grid, checking the result against the
// Cartesian closed form. main.py next to this file is the same program in
// Python.

#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/coordinate_map.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#include <pcms/utility/scope_guard.hpp>

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>

namespace
{

using pcms::Real;

constexpr int NumSteps = 4;
constexpr Real TimeStep = 0.25;

// The two closed forms of T agree to round-off.
constexpr Real SameFunctionTolerance = 1e-12;
// The transfer error is that of linear interpolation on the cylindrical
// grid, below 1e-2.
constexpr Real TransferTolerance = 1e-2;

// ## The closed forms
//
// A closed form that changes in time is a functor with the time as a member:
// AnalyticFunctor reaches the functor of a function, and the next evaluation
// sees the new time.
struct TemperatureRThetaZ
{
  Real t;
  KOKKOS_FUNCTION Real operator()(const pcms::AnalyticPoint& x) const
  {
    return x(0) * x(0) * Kokkos::cos(2.0 * (x(1) - t)) + x(2);
  }
};

struct TemperatureXYZ
{
  Real t;
  KOKKOS_FUNCTION Real operator()(const pcms::AnalyticPoint& x) const
  {
    return (x(0) * x(0) - x(1) * x(1)) * Kokkos::cos(2.0 * t) +
           2.0 * x(0) * x(1) * Kokkos::sin(2.0 * t) + x(2);
  }
};

bool Run()
{
  // ## Two grids in two coordinate systems
  //
  // The source grid's coordinates are (R, theta, Z), with R in [0.25, 2] and
  // theta in [-0.5, 2]; the target is the Cartesian box [0.5, 1.5] x [0, 1]
  // x [0, 1], which lies inside it.
  const auto cylindrical = pcms::csys::CreateCylindricalRThetaZ();
  const auto cartesian = pcms::csys::CreateCartesian(3);
  const auto source_space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(
      pcms::UniformGrid<3>{.edge_length = {1.75, 2.5, 1.0},
                           .bot_left = {0.25, -0.5, 0.0},
                           .divisions = {14, 20, 2}},
      cylindrical),
    1, 1);
  const auto target_space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(
      pcms::UniformGrid<3>{.edge_length = {1.0, 1.0, 1.0},
                           .bot_left = {0.5, 0.0, 0.0},
                           .divisions = {10, 10, 2}},
      cartesian),
    1, 1);

  // ## Spaces seen from Cartesian points
  //
  // CreateCartesianToCylindrical maps (x, y, z) to (R, theta, Z).
  // CreateMappedSpace(space, map) is `space` seen from the map's source
  // system: its geometry locates Cartesian points by their images in
  // cylindrical coordinates. A mapped space is the source of a transfer to
  // any Cartesian target.
  const auto to_cylindrical = pcms::CreateCartesianToCylindrical();

  // ## The same function in both systems
  //
  // An analytic space holds the functions of closed forms in one coordinate
  // system. The cylindrical closed form, interpolated through its mapped
  // space, and the Cartesian closed form, interpolated directly, give the
  // same values at the target's DOF holders.
  const auto in_cylindrical = pcms::CreateAnalyticSpace(cylindrical);
  const auto in_cartesian = pcms::CreateAnalyticSpace(cartesian);
  auto t_rtz = in_cylindrical->CreateFunction("T", TemperatureRThetaZ{0.0});
  auto t_xyz = in_cartesian->CreateFunction("T", TemperatureXYZ{0.0});

  auto from_rtz = target_space->CreateFunction<Real>("T from (R, theta, Z)");
  auto from_xyz = target_space->CreateFunction<Real>("T from (x, y, z)");
  pcms::CreateInterpolator<Real>(
    pcms::CreateMappedSpace(in_cylindrical, to_cylindrical), target_space)
    ->Apply(t_rtz, from_rtz);
  pcms::Interpolate(t_xyz, from_xyz);
  const Real difference = pcms::L2NormDifference(from_rtz, from_xyz);
  std::printf("the two closed forms differ by %.2e\n", difference);

  // ## A transfer in a time loop
  //
  // Operators are built once and applied every step: setting the source from
  // the closed form, the transfer from the cylindrical grid to the Cartesian
  // one, and the error integral on the target's quadrature. Building them
  // locates the points, which is the expensive part; applying them only
  // evaluates.
  auto source = source_space->CreateFunction<Real>("T");
  auto target = target_space->CreateFunction<Real>("T");
  const auto set_source =
    pcms::CreateInterpolator<Real>(in_cylindrical, source_space);
  const auto transfer = pcms::CreateInterpolator<Real>(
    pcms::CreateMappedSpace(source_space, to_cylindrical), target_space);
  const pcms::L2Integral error_of(target_space, in_cartesian);

  Real max_error = 0.0;
  std::printf("     t   L2 error\n");
  for (int step = 0; step < NumSteps; ++step) {
    const Real t = step * TimeStep;
    pcms::AnalyticFunctor<TemperatureRThetaZ>(t_rtz).t = t;
    pcms::AnalyticFunctor<TemperatureXYZ>(t_xyz).t = t;
    set_source->Apply(t_rtz, source);
    transfer->Apply(source, target);
    const Real error = error_of.NormDifference(target, t_xyz);
    std::printf("  %.2f   %.2e\n", t, error);
    max_error = std::fmax(max_error, error);
  }
  return difference < SameFunctionTolerance && max_error < TransferTolerance;
}

} // namespace

int main(int argc, char** argv)
{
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
