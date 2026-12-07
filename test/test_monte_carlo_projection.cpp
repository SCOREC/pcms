#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/field/coordinate_map.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/backends/omega_h/lagrange_layout.hpp>
#include "field_test_utils.hpp"
#include <vector>
#include "pcms/backends/omega_h/omega_h.hpp"
#include <pcms/transfer/detail/projection.hpp>

// ---------------------------------------------------------------------------
// Control variate projection
// ---------------------------------------------------------------------------

TEST_CASE("CreateControlVariateProjection: exact for fields in the target "
          "space even with few samples",
          "[monte_carlo][control_variate]")
{
  // For a globally linear field the control variate (target-space interpolant
  // of the source field) equals the source field, so the sampled residual is
  // identically zero and the projection is exact regardless of sample count.
  // That holds for any invertible mass matrix (delta = M^-1 0 = 0), so the
  // lumped variant must be exact here too.
  Omega_h::Library lib;
  auto source_mesh = pcms::test::BuildUnitSquare(lib, 1);
  auto target_mesh = pcms::test::BuildUnitSquare(lib, 0);
  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);

  auto source_field = source_space->CreateFunction<pcms::Real>();
  auto target_field = target_space->CreateFunction<pcms::Real>();
  const auto linear = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return 3.0 * x(0) - x(1) + 0.25;
  };
  pcms::Interpolate(pcms::test::AnalyticLike(linear, source_field),
                    source_field);

  const auto mass_type =
    GENERATE(pcms::MassMatrixType::Consistent, pcms::MassMatrixType::Lumped);
  CAPTURE(static_cast<int>(mass_type));

  auto projection = pcms::CreateControlVariateProjection(
    source_space, target_space,
    {.samples_per_element = 4, .mass_matrix_type = mass_type});
  projection->Apply(source_field, target_field);
  CHECK(pcms::L2NormDifference(
          target_field, pcms::test::AnalyticLike(linear, target_field)) < 1e-9);
}

TEST_CASE("CreateControlVariateProjection: reduces error vs plain Monte Carlo",
          "[monte_carlo][control_variate]")
{
  // For a non-linear field the control variate does not cancel f exactly, but
  // the residual is much smaller than f, so with identical sample counts and
  // seeds the control-variate projection must be closer to the exact
  // (intersection-quadrature) projection than the plain Monte Carlo one.
  Omega_h::Library lib;
  auto source_mesh = pcms::test::BuildUnitSquare(lib, 1);
  auto target_mesh = pcms::test::BuildUnitSquare(lib, 0);
  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);

  auto source_field = source_space->CreateFunction<pcms::Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return x(0) * x(0) + x(0) * x(1) + 0.5 * x(1) * x(1);
                      },
                      source_field),
                    source_field);

  // Reference: exact mesh-intersection quadrature projection.
  auto reference_field = target_space->CreateFunction<pcms::Real>();
  auto reference_projection =
    pcms::CreateConservativeProjection(source_space, target_space);
  reference_projection->Apply(source_field, reference_field);

  const int samples_per_element = 64;
  const uint64_t seed = 20240611;

  // Plain Monte Carlo projection.
  pcms::detail::ProjectionOptions mc_options;
  mc_options.quadrature = pcms::CreateMonteCarloQuadrature(
    target_space->GetGeometry(), samples_per_element, seed);
  mc_options.control_variate = false;
  auto mc_field = target_space->CreateFunction<pcms::Real>();
  pcms::detail::CreateProjection(source_space, target_space, mc_options)
    ->Apply(source_field, mc_field);

  // Control-variate projection with the same sampling configuration.
  auto cv_field = target_space->CreateFunction<pcms::Real>();
  auto cv_projection = pcms::CreateControlVariateProjection(
    source_space, target_space,
    {.samples_per_element = samples_per_element, .seed = seed});
  cv_projection->Apply(source_field, cv_field);
  const auto mc_error = pcms::detail::MaxDifference(mc_field, reference_field);
  const auto cv_error = pcms::detail::MaxDifference(cv_field, reference_field);
  CAPTURE(mc_error, cv_error);
  CHECK(cv_error < mc_error);
}

TEST_CASE("CreateProjection: a Monte Carlo quadrature uses the control variate "
          "by default",
          "[monte_carlo][control_variate]")
{
  Omega_h::Library lib;
  auto source_mesh = pcms::test::BuildUnitSquare(lib, 1);
  auto target_mesh = pcms::test::BuildUnitSquare(lib, 0);
  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);
  auto source = source_space->CreateFunction<pcms::Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return x(0) * x(0) + x(1);
                      },
                      source),
                    source);
  const int samples_per_element = 16;
  const uint64_t seed = 7;

  auto by_default = target_space->CreateFunction<pcms::Real>();
  pcms::detail::CreateProjection(
    source_space, target_space,
    {.quadrature = pcms::CreateMonteCarloQuadrature(target_space->GetGeometry(),
                                                    samples_per_element, seed)})
    ->Apply(source, by_default);
  auto explicit_cv = target_space->CreateFunction<pcms::Real>();
  pcms::CreateControlVariateProjection(
    source_space, target_space,
    {.samples_per_element = samples_per_element, .seed = seed})
    ->Apply(source, explicit_cv);

  CHECK(pcms::detail::MaxDifference(by_default, explicit_cv) < 1e-12);
}

// ---------------------------------------------------------------------------
// 3D
// ---------------------------------------------------------------------------

TEST_CASE(
  "CreateControlVariateProjection (3D): reduces error vs plain Monte Carlo",
  "[monte_carlo][control_variate][3d]")
{
  Omega_h::Library lib;
  auto source_mesh = pcms::test::BuildUnitCube(lib, 1);
  auto target_mesh = pcms::test::BuildUnitCube(lib, 2);
  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);

  auto source = source_space->CreateFunction<pcms::Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return x(0) * x(0) + x(1) * x(1) + x(2) * x(2);
                      },
                      source),
                    source);

  auto reference = target_space->CreateFunction<pcms::Real>();
  auto ref_proj =
    pcms::CreateConservativeProjection(source_space, target_space);
  ref_proj->Apply(source, reference);

  const int nsample = 64;
  const uint64_t seed = 20240611;

  pcms::detail::ProjectionOptions mc_options;
  mc_options.quadrature = pcms::CreateMonteCarloQuadrature(
    target_space->GetGeometry(), nsample, seed);
  mc_options.control_variate = false;
  auto mc_field = target_space->CreateFunction<pcms::Real>();
  pcms::detail::CreateProjection(source_space, target_space, mc_options)
    ->Apply(source, mc_field);

  auto cv_field = target_space->CreateFunction<pcms::Real>();
  auto cv = pcms::CreateControlVariateProjection(
    source_space, target_space, {.samples_per_element = nsample, .seed = seed});
  cv->Apply(source, cv_field);
  const auto mc_err = pcms::detail::MaxDifference(mc_field, reference);
  const auto cv_err = pcms::detail::MaxDifference(cv_field, reference);
  CAPTURE(mc_err, cv_err);
  CHECK(cv_err < mc_err);
}

namespace
{

// (x, y) -> (y, x)
struct SwapXY
{
  KOKKOS_FUNCTION void operator()(const Kokkos::Array<pcms::Real, 2>& x,
                                  Kokkos::Array<pcms::Real, 2>& out,
                                  Kokkos::Array<pcms::Real, 4>& jacobian) const
  {
    out[0] = x[1];
    out[1] = x[0];
    jacobian[0] = 0;
    jacobian[1] = 1;
    jacobian[2] = 1;
    jacobian[3] = 0;
  }
};

} // namespace

TEST_CASE("CreateControlVariateProjection from a mapped space maps the "
          "sample points",
          "[monte_carlo][control_variate]")
{
  Omega_h::Library lib;
  auto source_mesh = pcms::test::BuildUnitSquare(lib, 1);
  auto target_mesh = pcms::test::BuildUnitSquare(lib, 0);
  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);

  auto source_field = source_space->CreateFunction<pcms::Real>();
  auto target_field = target_space->CreateFunction<pcms::Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return 3.0 * x(0) - x(1) + 0.25;
                      },
                      source_field),
                    source_field);

  auto projection = pcms::detail::CreateProjection(
    pcms::CreateMappedSpace(source_space,
                            pcms::CreateCoordinateMap<2, 2>(
                              pcms::csys::CreateCartesian(2),
                              pcms::csys::CreateCartesian(2), SwapXY{})),
    target_space,
    {.quadrature =
       pcms::CreateMonteCarloQuadrature(target_space->GetGeometry(), 4),
     .control_variate = true});
  projection->Apply(source_field, target_field);
  CHECK(pcms::L2NormDifference(target_field,
                               pcms::test::AnalyticLike(
                                 KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                                   return 3.0 * x(1) - x(0) + 0.25;
                                 },
                                 target_field)) < 1e-9);
}
