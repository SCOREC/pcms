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
#include <string>

namespace
{

using pcms::Real;

constexpr int NumPoints = 5;

constexpr Real Tolerance = 1e-2;

bool Check(bool passed, const std::string& what)
{
  if (!passed) {
    std::fprintf(stderr, "FAILED: %s\n", what.c_str());
  }
  return passed;
}

bool Run()
{
  const auto cartesian = pcms::csys::CreateCartesian(2);
  const pcms::UniformGrid<2> grid{
    .edge_length = {1.0, 1.0}, .bot_left = {0.0, 0.0}, .divisions = {16, 16}};
  const auto geometry = pcms::uniform_grid::CreateGeometry(grid, cartesian);

  const auto space = pcms::CreateLagrangeSpace(geometry, 1, 1);
  auto u = space->CreateFunction<Real>("u");

  const auto exact = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return Kokkos::sin(Kokkos::numbers::pi * x(0)) *
           Kokkos::cos(Kokkos::numbers::pi * x(1));
  };
  pcms::Interpolate(exact, u);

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

  const auto reference = pcms::CopyToHost(
    pcms::Evaluate(pcms::CreateAnalyticFunction(exact, cartesian), at));

  const auto host_points =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), points);
  Real max_error = 0.0;
  std::printf("%7s %7s %8s %8s\n", "x", "y", "u", "exact");
  for (int i = 0; i < NumPoints; ++i) {
    const Real v = values.GetValues()(i, 0);
    const Real e = reference.GetValues()(i, 0);
    std::printf("%7.3f %7.3f %8.4f %8.4f\n", host_points(i, 0),
                host_points(i, 1), v, e);
    max_error = std::fmax(max_error, std::fabs(v - e));
  }

  const Real l2_error = pcms::L2NormDifference(u, exact);
  std::printf("\nmax error at the points: %.2e\n", max_error);
  std::printf("L2 error: %.2e\n", l2_error);
  bool ok = Check(max_error < Tolerance, "the max error at the points");
  ok = Check(l2_error < Tolerance, "the L2 error") && ok;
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
