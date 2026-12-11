// mesh-fields: Lagrange functions of order 0, 1 and 2 on an unstructured
// mesh, and how fast their interpolation error falls with the mesh size.
//
// README.md explains the program and its output; main.py next to this file
// is the same program in Python.

#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/configuration.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/geometry/quadrature.hpp>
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

// cells per side of the meshes of the unit square
constexpr std::array<int, 4> Divisions{4, 8, 16, 32};

// A space of each order, with the backend that provides it: Omega_h's own
// Lagrange spaces have orders 0 and 1, the MeshFields ones orders 1 and 2.
struct Order
{
  int order;
  pcms::LagrangeBackend backend;
};

// A rate measured between the two finest meshes may fall short of p + 1 by
// a little.
constexpr Real RateTolerance = 0.2;

// Prints "FAILED: <what>" to stderr unless `passed`; returns `passed`.
bool Check(bool passed, const std::string& what)
{
  if (!passed) {
    std::fprintf(stderr, "FAILED: %s\n", what.c_str());
  }
  return passed;
}

bool Run(Omega_h::Library& library)
{
  // build_box partitions each mesh over all ranks; every call below is
  // collective over the ranks, and rank 0 prints the results and checks them.
  const auto world = library.world();
  const bool root = world->rank() == 0;
  std::vector<Order> orders{{0, pcms::LagrangeBackend::OmegaH},
                            {1, pcms::LagrangeBackend::OmegaH}};
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
  orders.push_back({2, pcms::LagrangeBackend::MeshFields});
#endif

  // ## The closed form, as a function
  //
  // CreateAnalyticFunction makes a Function of the closed form, in a space
  // of its own; its space is the source the error integrals below evaluate.
  const auto cartesian = pcms::csys::CreateCartesian(2);
  const auto exact = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return Kokkos::sin(2.0 * Kokkos::numbers::pi * x(0)) *
           Kokkos::sin(Kokkos::numbers::pi * x(1));
  };
  const auto exact_function = pcms::CreateAnalyticFunction(exact, cartesian);

  // errors[o][k]: the L2 error of order orders[o] on mesh k
  std::vector<std::array<Real, Divisions.size()>> errors(orders.size());
  for (std::size_t k = 0; k < Divisions.size(); ++k) {
    // ## The mesh and its geometry
    //
    // build_box meshes the unit square with 2 n^2 triangles. The geometry
    // refers to the mesh, which must outlive it.
    const int n = Divisions[k];
    auto mesh =
      Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0, n, n, 0);
    const auto geometry = pcms::omega_h::CreateGeometry(mesh, cartesian);

    // ## A quadrature for the error
    //
    // Each Lagrange space has its own quadrature, but the order 0 one is the
    // centroid rule, where the interpolant is exact. The error is measured
    // with the order 2 Gauss rule of the mesh for every order.
    const auto quadrature = pcms::CreateGaussQuadrature(geometry, 2);

    for (std::size_t o = 0; o < orders.size(); ++o) {
      // ## One space per order, on the same geometry
      const auto space = pcms::CreateLagrangeSpace(
        geometry, orders[o].order, 1, {.backend = orders[o].backend});
      auto u = space->CreateFunction<Real>("u");
      pcms::Interpolate(exact, u);

      // L2Integral pairs functions of `space` with those of another source,
      // here the analytic space, on the given quadrature.
      const pcms::L2Integral error_of(space, exact_function.GetSpacePtr(),
                                      quadrature);
      errors[o][k] = error_of.NormDifference(u, exact_function);
    }
  }

  // ## The convergence table
  //
  // The rate between meshes k - 1 and k is log2(e[k - 1] / e[k]), as each
  // mesh halves the size of the previous one. The check is on the rate
  // between the two finest meshes.
  // Every check runs: `Check(...) && ok`, not `ok && Check(...)`.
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
