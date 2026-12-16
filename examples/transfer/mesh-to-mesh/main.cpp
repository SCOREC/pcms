#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/scope_guard.hpp>

#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <cstdio>
#include <cstdlib>
#include <exception>

int main(int argc, char** argv)
try {
  const pcms::ScopeGuard guard(argc, argv);
  Omega_h::Library library;
  const auto world = library.world();
  const auto cartesian = pcms::csys::CreateCartesian(2);
  auto source_mesh =
    Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0, 8, 8, 0);
  auto target_mesh =
    Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0, 5, 5, 0);

  const auto source_geometry =
    pcms::omega_h::CreateGeometry(source_mesh, cartesian);
  const auto target_geometry =
    pcms::omega_h::CreateGeometry(target_mesh, cartesian);
  // Use the Omega_h evaluator for the transpose required by projection.
  const pcms::LagrangeOptions options{.backend = pcms::LagrangeBackend::OmegaH};
  const auto source_space =
    pcms::CreateLagrangeSpace(source_geometry, 1, 1, options);
  const auto target_space =
    pcms::CreateLagrangeSpace(target_geometry, 1, 1, options);
  auto source = source_space->CreateFunction<pcms::Real>("u");
  auto target = target_space->CreateFunction<pcms::Real>("u");

  pcms::Interpolate(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
      return x(0) * x(0) + x(1) * x(1);
    },
    source);
  pcms::Project(source, target);

  const auto error = pcms::L2NormDifference(target, source);
  if (world->rank() == 0) {
    std::printf("L2 transfer error = %.3e\n", error);
  }
  return error < 0.02 ? EXIT_SUCCESS : EXIT_FAILURE;
} catch (const std::exception& e) {
  std::fprintf(stderr, "error: %s\n", e.what());
  return EXIT_FAILURE;
}
