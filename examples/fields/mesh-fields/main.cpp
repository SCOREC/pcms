// mesh-fields: Lagrange functions of order 0, 1 and 2 on an unstructured
// mesh, and how fast their interpolation error falls with the mesh size.
//
// The geometry here is an Omega_h mesh of triangles. On one geometry, spaces
// of different orders put their DOF holders on different entities: order 0
// on the cells (one value per triangle), order 1 on the vertices, order 2 on
// the vertices and the edges. Interpolating a smooth function on a mesh of
// size h has an L2 error of order h^(p + 1) for order p; the program measures
// it on four meshes and checks those rates. main.py next to this file is the
// same program in Python.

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

bool Run(Omega_h::Library& library)
{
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
    auto mesh = Omega_h::build_box(library.world(), OMEGA_H_SIMPLEX, 1.0, 1.0,
                                   0.0, n, n, 0);
    const auto geometry = pcms::omega_h::CreateGeometry(mesh, cartesian);

    // ## A quadrature for the error
    //
    // Each Lagrange space has its own quadrature, but the order-0 one is the
    // centroid rule, where the interpolant is exact. The error is measured
    // with the order-2 Gauss rule of the mesh for every order.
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
  // mesh halves the size of the previous one.
  bool ok = true;
  for (std::size_t o = 0; o < orders.size(); ++o) {
    std::printf("order %d\n     n   L2 error   rate\n", orders[o].order);
    Real rate = 0.0;
    for (std::size_t k = 0; k < Divisions.size(); ++k) {
      if (k == 0) {
        std::printf("  %4d   %.2e\n", Divisions[k], errors[o][k]);
        continue;
      }
      rate = std::log2(errors[o][k - 1] / errors[o][k]);
      std::printf("  %4d   %.2e   %.2f\n", Divisions[k], errors[o][k], rate);
    }
    const Real expected = orders[o].order + 1;
    if (rate < expected - RateTolerance) {
      std::fprintf(stderr, "FAILED: order %d converges at rate %.2f, not %g\n",
                   orders[o].order, rate, expected);
      ok = false;
    }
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
