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

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>

namespace
{

using pcms::Real;

constexpr int NumSteps = 4;
constexpr Real TimeStep = 0.25;

constexpr Real SameFunctionTolerance = 1e-12;
constexpr Real RoundOff = 1e-13;
constexpr Real TransferTolerance = 1e-2;

bool Check(bool passed, const std::string& what)
{
  if (!passed) {
    std::fprintf(stderr, "FAILED: %s\n", what.c_str());
  }
  return passed;
}

std::string Format(Real value)
{
  if (value < RoundOff) {
    return "< 1e-13";
  }
  char text[16];
  std::snprintf(text, sizeof(text), "%.2e", value);
  return text;
}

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

  // The interpolator queries the source at Cartesian target points.
  const auto to_cylindrical = pcms::CreateCartesianToCylindrical();

  const auto in_cylindrical = pcms::CreateAnalyticSpace(cylindrical);
  const auto in_cartesian = pcms::CreateAnalyticSpace(cartesian);
  const auto t_rtz =
    in_cylindrical->CreateFunction("T", TemperatureRThetaZ{0.0});
  const auto t_xyz = in_cartesian->CreateFunction("T", TemperatureXYZ{0.0});

  auto from_rtz = target_space->CreateFunction<Real>("T from (R, theta, Z)");
  auto from_xyz = target_space->CreateFunction<Real>("T from (x, y, z)");
  pcms::CreateInterpolator<Real>(
    pcms::CreateMappedSpace(in_cylindrical, to_cylindrical), target_space)
    ->Apply(t_rtz, from_rtz);
  pcms::Interpolate(t_xyz, from_xyz);
  const Real difference = pcms::L2NormDifference(from_rtz, from_xyz);
  std::printf("difference of the two closed forms: %s\n",
              Format(difference).c_str());
  bool ok = Check(difference < SameFunctionTolerance,
                  "the difference of the two closed forms");

  auto source = source_space->CreateFunction<Real>("T");
  auto target = target_space->CreateFunction<Real>("T");
  const auto set_source =
    pcms::CreateInterpolator<Real>(in_cylindrical, source_space);
  const auto transfer = pcms::CreateInterpolator<Real>(
    pcms::CreateMappedSpace(source_space, to_cylindrical), target_space);
  const pcms::L2Integral error_of(target_space, in_cartesian);

  std::printf("\n%5s %9s\n", "t", "L2 error");
  for (int step = 0; step < NumSteps; ++step) {
    const Real t = step * TimeStep;
    set_source->Apply(
      in_cylindrical->CreateFunction("T", TemperatureRThetaZ{t}), source);
    transfer->Apply(source, target);
    const Real error = error_of.NormDifference(
      target, in_cartesian->CreateFunction("T", TemperatureXYZ{t}));
    std::printf("%5.2f %9.2e\n", t, error);
    ok = Check(error < TransferTolerance,
               "t = " + std::to_string(t) + ": the L2 error") &&
         ok;
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
  const pcms::ScopeGuard guard(argc, argv);
  try {
    return Run() ? EXIT_SUCCESS : EXIT_FAILURE;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return EXIT_FAILURE;
  }
}
