#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/configuration.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/scope_guard.hpp>

#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <vector>

namespace
{

using pcms::Real;

constexpr std::array<int, 4> Divisions{4, 8, 16, 32};

struct Order
{
  int order;
  pcms::LagrangeBackend backend;
};

constexpr Real RateTolerance = 0.2;

bool Check(bool passed, const std::string& what)
{
  if (!passed) {
    std::fprintf(stderr, "FAILED: %s\n", what.c_str());
  }
  return passed;
}

bool Run(Omega_h::Library& library)
{
  const auto world = library.world();
  const bool root = world->rank() == 0;
  std::vector<Order> orders{{0, pcms::LagrangeBackend::OmegaH},
                            {1, pcms::LagrangeBackend::OmegaH}};
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
  orders.push_back({2, pcms::LagrangeBackend::MeshFields});
#endif

  const auto cartesian = pcms::csys::CreateCartesian(2);
  const auto exact = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return Kokkos::sin(2.0 * Kokkos::numbers::pi * x(0)) *
           Kokkos::sin(Kokkos::numbers::pi * x(1));
  };
  const auto exact_function = pcms::CreateAnalyticFunction(exact, cartesian);

  std::vector<std::array<Real, Divisions.size()>> errors(orders.size());
  for (std::size_t k = 0; k < Divisions.size(); ++k) {
    const int n = Divisions[k];
    auto mesh =
      Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0, n, n, 0);
    const auto geometry = pcms::omega_h::CreateGeometry(mesh, cartesian);

    for (std::size_t o = 0; o < orders.size(); ++o) {
      const auto space = pcms::CreateLagrangeSpace(
        geometry, orders[o].order, 1, {.backend = orders[o].backend});
      auto u = space->CreateFunction<Real>("u");
      pcms::Interpolate(exact, u);

      errors[o][k] = pcms::L2NormDifference(u, exact_function);
    }
  }

  bool ok = true;
  if (!root) {
    return ok;
  }
  std::printf("ranks: %d\n\n", world->size());
  std::printf("%5s %5s %9s %5s\n", "order", "n", "L2 error", "rate");
  for (std::size_t o = 0; o < orders.size(); ++o) {
    const int order = orders[o].order;
    std::printf("%5d %5d %9.2e\n", order, Divisions[0], errors[o][0]);
    Real rate = 0.0;
    for (std::size_t k = 1; k < Divisions.size(); ++k) {
      rate = std::log2(errors[o][k - 1] / errors[o][k]);
      std::printf("%5d %5d %9.2e %5.2f\n", order, Divisions[k], errors[o][k],
                  rate);
    }
    ok = Check(rate > order + 1 - RateTolerance,
               "order " + std::to_string(order) + ": the convergence rate") &&
         ok;
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
  const pcms::ScopeGuard guard(argc, argv);
  try {
    Omega_h::Library library;
    return Run(library) ? EXIT_SUCCESS : EXIT_FAILURE;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return EXIT_FAILURE;
  }
}
