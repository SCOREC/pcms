#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <Omega_h_mesh.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_for.hpp>
#include <pcms/backends/omega_h/omega_h.hpp>
#include "pcms/transfer/interpolator.hpp"
#include "pcms/field/function_spaces.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/assert.hpp"
#include "field_test_utils.hpp"
#include <Kokkos_Core.hpp>
#include <vector>
#include "pcms/utility/coordinate_systems/cartesian.hpp"

namespace pcms
{
using omega_h::CreateGeometry;
} // namespace pcms

using pcms::Real;

KOKKOS_INLINE_FUNCTION static Real interpolation_linear_f(Real x, Real y)
{
  return -0.3 * x + 0.5 * y;
}

TEST_CASE("interpolate linear 2d omega_h_field")
{
  auto lib = Omega_h::Library{};
  auto world = lib.world();
  auto mesh =
    Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1, 1, 0, 100, 100, 0, false);
  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(geometry, 1, 1);
  auto field = factory->CreateFunction<Real>();
  auto interpolated = factory->CreateFunction<Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return -0.3 * x(0) + 0.5 * x(1);
                      },
                      field),
                    field);

  const auto interp = pcms::CreateInterpolator<Real>(factory, factory);
  interp->Apply(field, interpolated);
  auto interpolated_dof = pcms::detail::FlattenToRank1View(
    interpolated.GetDOFHolderDataHost().GetValues());
  auto original_dof =
    pcms::detail::FlattenToRank1View(field.GetDOFHolderDataHost().GetValues());
  REQUIRE(interpolated_dof.size() == original_dof.size());
  for (int i = 0; i < static_cast<int>(interpolated_dof.size()); ++i) {
    REQUIRE_THAT(interpolated_dof[i],
                 Catch::Matchers::WithinRel(original_dof[i], 0.001) ||
                   Catch::Matchers::WithinAbs(original_dof[i], 1E-10));
  }
}

#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
TEST_CASE("interpolate quadratic 2d meshfields_field")
{
  auto lib = Omega_h::Library{};
  auto world = lib.world();
  auto mesh =
    Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1, 1, 0, 100, 100, 0, false);
  auto geometry =
    pcms::omega_h::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory2 = pcms::CreateLagrangeSpace(
    geometry, 2, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::MeshFields});
  auto field = factory2->CreateFunction<Real>();
  auto interpolated = factory2->CreateFunction<Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return interpolation_linear_f(x(0), x(1));
                      },
                      field),
                    field);

  const auto interp = pcms::CreateInterpolator<Real>(factory2, factory2);
  interp->Apply(field, interpolated);

  auto interpolated_dof = pcms::detail::FlattenToRank1View(
    interpolated.GetDOFHolderDataHost().GetValues());
  auto original_dof =
    pcms::detail::FlattenToRank1View(field.GetDOFHolderDataHost().GetValues());
  REQUIRE(interpolated_dof.size() == original_dof.size());
  for (int i = 0; i < static_cast<int>(interpolated_dof.size()); ++i) {
    REQUIRE_THAT(interpolated_dof[i],
                 Catch::Matchers::WithinRel(original_dof[i], 0.001) ||
                   Catch::Matchers::WithinAbs(original_dof[i], 1E-10));
  }
}
#endif

TEST_CASE("interpolate quadratic 2d omega_h_field throws")
{
  auto lib = Omega_h::Library{};
  auto world = lib.world();
  auto mesh =
    Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1, 1, 0, 100, 100, 0, false);

  REQUIRE_THROWS_AS(
    pcms::CreateLagrangeSpace(
      pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian()), 2, 1,
      pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH}),
    pcms::pcms_error);
}

// Interpolator<T> test: construct once (localize), apply twice with different
// source data, verify correct results each time. This demonstrates that the
// localization only happens once (at construction) while Apply can be called
// cheaply in a coupling loop.
TEST_CASE("Interpolator: construct once, apply twice with different data")
{
  auto lib = Omega_h::Library{};
  auto world = lib.world();
  auto mesh =
    Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1, 1, 0, 100, 100, 0, false);
  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(geometry, 1, 1);

  auto source = factory->CreateFunction<Real>();
  auto target = factory->CreateFunction<Real>();

  // Construct Interpolator once — localization happens here.
  // Because source and target share the same layout (same factory),
  // the target DOF holder coordinates are the source mesh node coordinates.
  const auto interp = pcms::CreateInterpolator<pcms::Real>(factory, factory);

  // First application: linear function f(x,y) = -0.3*x + 0.5*y
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return -0.3 * x(0) + 0.5 * x(1);
                      },
                      source),
                    source);
  interp->Apply(source, target);

  {
    auto src_dof = pcms::detail::FlattenToRank1View(
      source.GetDOFHolderDataHost().GetValues());
    auto tgt_dof = pcms::detail::FlattenToRank1View(
      target.GetDOFHolderDataHost().GetValues());
    REQUIRE(tgt_dof.size() == src_dof.size());
    for (int i = 0; i < static_cast<int>(tgt_dof.size()); ++i) {
      REQUIRE_THAT(tgt_dof[i], Catch::Matchers::WithinRel(src_dof[i], 0.001) ||
                                 Catch::Matchers::WithinAbs(src_dof[i], 1E-10));
    }
  }

  // Second application: constant function f(x,y) = 7.0
  // Apply is called without re-constructing the interpolator (no
  // re-localization).
  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return 7.0; }, source),
    source);
  interp->Apply(source, target);

  {
    auto tgt_dof = pcms::detail::FlattenToRank1View(
      target.GetDOFHolderDataHost().GetValues());
    for (int i = 0; i < static_cast<int>(tgt_dof.size()); ++i) {
      REQUIRE_THAT(tgt_dof[i], Catch::Matchers::WithinAbs(7.0, 1E-10));
    }
  }
}
