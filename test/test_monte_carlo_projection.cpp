#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/field/coordinate_map.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/backends/omega_h/lagrange_layout.hpp>
#include "field_test_utils.hpp"
#include <random>
#include <vector>
#include "pcms/backends/omega_h/omega_h.hpp"

// ---------------------------------------------------------------------------
// Control variate projection
// ---------------------------------------------------------------------------

TEST_CASE("A control-variate projection: exact for fields in the target "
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
  pcms::Interpolate(linear, source_field);

  const auto mass_type =
    GENERATE(pcms::MassMatrixType::Consistent, pcms::MassMatrixType::Lumped);
  CAPTURE(static_cast<int>(mass_type));

  auto projection = pcms::CreateProjection(
    source_space, target_space,
    {.integration = pcms::MonteCarlo{4}, .mass = {.type = mass_type}});
  projection->Apply(source_field, target_field);
  CHECK(pcms::L2NormDifference(target_field, linear) < 1e-9);
}

TEST_CASE("A control-variate projection: reduces error vs plain Monte Carlo",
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
  const auto quadratic = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return x(0) * x(0) + x(0) * x(1) + 0.5 * x(1) * x(1);
  };
  pcms::Interpolate(quadratic, source_field);

  // Reference: exact mesh-intersection quadrature projection.
  auto reference_field = target_space->CreateFunction<pcms::Real>();
  auto reference_projection = pcms::CreateProjection(
    source_space, target_space, {.integration = pcms::Intersection{}});
  reference_projection->Apply(source_field, reference_field);

  const int samples_per_element = 64;
  const uint64_t seed = 20240611;

  // Plain Monte Carlo projection.
  auto mc_field = target_space->CreateFunction<pcms::Real>();
  pcms::CreateProjection(
    source_space, target_space,
    {.integration = pcms::MonteCarlo{samples_per_element, seed},
     .control_variate = pcms::NoControlVariate{}})
    ->Apply(source_field, mc_field);

  // Control-variate projection with the same sampling configuration.
  auto cv_field = target_space->CreateFunction<pcms::Real>();
  auto cv_projection = pcms::CreateProjection(
    source_space, target_space,
    {.integration = pcms::MonteCarlo{samples_per_element, seed}});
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
  const auto quadratic = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return x(0) * x(0) + x(1);
  };
  pcms::Interpolate(quadratic, source);
  const int samples_per_element = 16;
  const uint64_t seed = 7;

  auto by_default = target_space->CreateFunction<pcms::Real>();
  pcms::CreateProjection(
    source_space, target_space,
    {.integration = pcms::CreateMonteCarloQuadrature(
       target_space->GetGeometry(), samples_per_element, seed)})
    ->Apply(source, by_default);
  auto explicit_cv = target_space->CreateFunction<pcms::Real>();
  pcms::CreateProjection(
    source_space, target_space,
    {.integration = pcms::MonteCarlo{samples_per_element, seed},
     .control_variate =
       pcms::CreateInterpolator<pcms::Real>(source_space, target_space)})
    ->Apply(source, explicit_cv);

  CHECK(pcms::detail::MaxDifference(by_default, explicit_cv) < 1e-12);
}

// ---------------------------------------------------------------------------
// 3D
// ---------------------------------------------------------------------------

TEST_CASE(
  "A control-variate projection (3D): reduces error vs plain Monte Carlo",
  "[monte_carlo][control_variate][3d]")
{
  Omega_h::Library lib;
  auto source_mesh = pcms::test::BuildUnitCube(lib, 1);
  auto target_mesh = pcms::test::BuildUnitCube(lib, 2);
  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);

  auto source = source_space->CreateFunction<pcms::Real>();
  const auto quadratic = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return x(0) * x(0) + x(1) * x(1) + x(2) * x(2);
  };
  pcms::Interpolate(quadratic, source);

  auto reference = target_space->CreateFunction<pcms::Real>();
  auto ref_proj = pcms::CreateProjection(source_space, target_space,
                                         {.integration = pcms::Intersection{}});
  ref_proj->Apply(source, reference);

  const int nsample = 64;
  const uint64_t seed = 20240611;

  auto mc_field = target_space->CreateFunction<pcms::Real>();
  pcms::CreateProjection(source_space, target_space,
                         {.integration = pcms::MonteCarlo{nsample, seed},
                          .control_variate = pcms::NoControlVariate{}})
    ->Apply(source, mc_field);

  auto cv_field = target_space->CreateFunction<pcms::Real>();
  auto cv =
    pcms::CreateProjection(source_space, target_space,
                           {.integration = pcms::MonteCarlo{nsample, seed}});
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

TEST_CASE("A control-variate projection from a mapped space maps the "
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
  const auto linear = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return 3.0 * x(0) - x(1) + 0.25;
  };
  const auto swapped_linear = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return 3.0 * x(1) - x(0) + 0.25;
  };
  pcms::Interpolate(linear, source_field);

  auto projection = pcms::CreateProjection(
    pcms::CreateMappedSpace(source_space,
                            pcms::CreateCoordinateMap<2, 2>(
                              pcms::csys::CreateCartesian(2),
                              pcms::csys::CreateCartesian(2), SwapXY{})),
    target_space, {.integration = pcms::MonteCarlo{4}});
  projection->Apply(source_field, target_field);
  CHECK(pcms::L2NormDifference(target_field, swapped_linear) < 1e-9);
}

TEST_CASE("A projection with a sampled mass matrix gives 0 on the basis "
          "functions without samples",
          "[monte_carlo][mass]")
{
  Omega_h::Library lib;
  auto mesh = pcms::test::BuildSquareMesh(lib, 8);
  const auto space = pcms::test::MakeP1Space(mesh);
  const auto& geometry = *space->GetGeometry();
  // particles in x < 0.5 only
  constexpr int NumParticles = 4000;
  std::mt19937 rng(11);
  std::uniform_real_distribution<pcms::Real> uniform(0.0, 1.0);
  std::vector<pcms::Real> points;
  for (int p = 0; p < NumParticles; ++p) {
    points.push_back(0.5 * uniform(rng));
    points.push_back(uniform(rng));
  }
  Kokkos::View<pcms::Real*, pcms::DeviceMemorySpace> weights("weights",
                                                             NumParticles);
  Kokkos::deep_copy(weights, 0.5 / NumParticles);
  const pcms::Quadrature particles{pcms::test::Bind(geometry, points), weights};
  const auto linear = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return 1.0 + 2.0 * x(0) - x(1);
  };
  auto source = space->CreateFunction<pcms::Real>();
  pcms::Interpolate(linear, source);
  const auto mass_type =
    GENERATE(pcms::MassMatrixType::Consistent, pcms::MassMatrixType::Lumped);
  CAPTURE(static_cast<int>(mass_type));
  auto target = space->CreateFunction<pcms::Real>();
  pcms::CreateProjection(
    space, space,
    {.integration = particles,
     .control_variate = pcms::NoControlVariate{},
     .preserve = std::monostate{},
     .mass = {.type = mass_type, .integration = particles}})
    ->Apply(source, target);
  const auto x = pcms::test::CopyCoordinatesToHost(
    space->GetDOFHolderCoordinates().GetValues());
  const auto values = target.GetDOFHolderDataHost().GetValues();
  for (std::size_t i = 0; i < x.extent(0); ++i) {
    CAPTURE(x(i, 0), x(i, 1));
    if (x(i, 0) > 0.6) {
      CHECK(values(i, 0) == 0.0);
    } else if (x(i, 0) < 0.3 && mass_type == pcms::MassMatrixType::Consistent) {
      // the discrete least squares fit of a linear field is the field
      CHECK_THAT(values(i, 0), Catch::Matchers::WithinAbs(
                                 1.0 + 2.0 * x(i, 0) - x(i, 1), 1e-8));
    }
  }
}

TEST_CASE("a cross-fitted control variate projection is exact for constants",
          "[monte_carlo][control_variate][cross_fit]")
{
  Omega_h::Library lib;
  auto source_mesh = pcms::test::BuildSquareMesh(lib, 8);
  auto target_mesh = pcms::test::BuildSquareMesh(lib, 3);
  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);
  auto source = source_space->CreateFunction<pcms::Real>();
  pcms::detail::Const(pcms::Real(2.5), source);
  const auto mass_type =
    GENERATE(pcms::MassMatrixType::Consistent, pcms::MassMatrixType::Lumped);
#ifdef PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION
  const int mls_degree = GENERATE(-1, 0, 1);
#else
  const int mls_degree = -1;
#endif
  for (std::uint64_t seed = 1; seed <= 5; ++seed) {
    CAPTURE(seed, static_cast<int>(mass_type), mls_degree);
    auto target = target_space->CreateFunction<pcms::Real>();
    pcms::CreateProjection(
      source_space, target_space,
      {.integration = pcms::MonteCarlo{8, seed},
       .control_variate =
         pcms::CrossFit{.seed = seed, .mls_degree = mls_degree},
       .preserve = std::monostate{},
       .mass = {.type = mass_type}})
      ->Apply(source, target);
    const auto values = target.GetDOFHolderDataHost().GetValues();
    for (std::size_t i = 0; i < values.extent(0); ++i) {
      CHECK(values(i, 0) == Catch::Approx(2.5).margin(1e-10));
    }
  }
}

#ifdef PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION
TEST_CASE("a cross-fitted control variate projection by linear moving least "
          "squares is exact for linear fields",
          "[monte_carlo][control_variate][cross_fit]")
{
  Omega_h::Library lib;
  auto source_mesh = pcms::test::BuildSquareMesh(lib, 8);
  auto target_mesh = pcms::test::BuildSquareMesh(lib, 3);
  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);
  auto source = source_space->CreateFunction<pcms::Real>();
  const auto linear = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return 3 * x(0) - x(1) + 0.25;
  };
  pcms::Interpolate(linear, source);
  for (std::uint64_t seed = 1; seed <= 5; ++seed) {
    CAPTURE(seed);
    auto target = target_space->CreateFunction<pcms::Real>();
    pcms::CreateProjection(
      source_space, target_space,
      {.integration = pcms::MonteCarlo{8, seed},
       .control_variate = pcms::CrossFit{.seed = seed, .mls_degree = 1},
       .preserve = std::monostate{}})
      ->Apply(source, target);
    CHECK(pcms::L2NormDifference(target, linear) < 1e-6);
  }
}
#endif

TEST_CASE("Monte Carlo projection of a source finer than the target: the "
          "cross fit does not alias as the interpolant does",
          "[monte_carlo][control_variate][cross_fit]")
{
  Omega_h::Library lib;
  auto source_mesh = pcms::test::BuildSquareMesh(lib, 24);
  auto target_mesh = pcms::test::BuildSquareMesh(lib, 3);
  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);
  auto source = source_space->CreateFunction<pcms::Real>();
  pcms::Interpolate(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
      return Kokkos::sin(20 * x(0)) * Kokkos::cos(17 * x(1)) + x(0);
    },
    source);
  auto reference = target_space->CreateFunction<pcms::Real>();
  pcms::CreateProjection(source_space, target_space,
                         {.integration = pcms::Intersection{}})
    ->Apply(source, reference);
  const pcms::L2Integral norm(target_space);
  const auto error = [&](pcms::ControlVariate control_variate) {
    pcms::Real sum = 0;
    for (std::uint64_t seed = 1; seed <= 10; ++seed) {
      auto target = target_space->CreateFunction<pcms::Real>();
      pcms::CreateProjection(source_space, target_space,
                             {.integration = pcms::MonteCarlo{16, seed},
                              .control_variate = control_variate,
                              .preserve = std::monostate{}})
        ->Apply(source, target);
      const auto e = norm.NormDifference(target, reference);
      sum += e * e;
    }
    return std::sqrt(sum / 10);
  };
  const auto interpolant =
    error(pcms::CreateInterpolator<pcms::Real>(source_space, target_space));
  const auto cross_fit = error(pcms::CrossFit{});
  CAPTURE(interpolant, cross_fit);
  CHECK(cross_fit < interpolant);
}

TEST_CASE("a cross-fitted control variate needs a sampled integration and two "
          "folds",
          "[monte_carlo][control_variate][cross_fit]")
{
  Omega_h::Library lib;
  auto mesh = pcms::test::BuildSquareMesh(lib, 2);
  auto space = pcms::test::MakeP1Space(mesh);
  CHECK_THROWS_WITH(
    pcms::CreateProjection(space, space,
                           {.integration = pcms::MonteCarlo{4},
                            .control_variate = pcms::CrossFit{.folds = 1}}),
    Catch::Matchers::ContainsSubstring("2 folds"));
  CHECK_THROWS_WITH(
    pcms::CreateProjection(space, space, {.control_variate = pcms::CrossFit{}}),
    Catch::Matchers::ContainsSubstring("sampled integration"));
}
