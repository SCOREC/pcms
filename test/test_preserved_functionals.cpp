#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/detail/field_ops.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/constrained.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/transfer/projection.hpp>
#include "field_test_utils.hpp"
#include <memory>
#include <vector>

using pcms::Real;

namespace
{

struct SmoothFunction
{
  KOKKOS_FUNCTION Real operator()(const pcms::AnalyticPoint& x) const
  {
    return Kokkos::exp(x(0) + x(1)) + x(0) * x(1);
  }
};

constexpr SmoothFunction Smooth{};

// the source and the target spaces of unrelated triangulations, and the
// source interpolating Smooth
struct Spaces
{
  Omega_h::Library lib;
  Omega_h::Mesh source_mesh = pcms::test::BuildSquareMesh(lib, 5);
  Omega_h::Mesh target_mesh = pcms::test::BuildSquareMesh(lib, 3);
  std::shared_ptr<const pcms::FunctionSpace> source_space =
    pcms::test::MakeP1Space(source_mesh);
  std::shared_ptr<const pcms::FunctionSpace> target_space =
    pcms::test::MakeP1Space(target_mesh);
  pcms::Function<Real> source = [this] {
    auto f = source_space->CreateFunction<Real>();
    pcms::Interpolate(Smooth, f);
    return f;
  }();

  // the projection, constrained if `constraints` is not empty
  pcms::Function<Real> Project(
    pcms::ProjectionOptions options = {},
    std::vector<pcms::LinearConstraint> constraints = {}) const
  {
    auto target = target_space->CreateFunction<Real>();
    std::shared_ptr<const pcms::TransferOperator<Real>> op =
      pcms::CreateProjection(source_space, target_space, std::move(options));
    if (!constraints.empty()) {
      op = pcms::CreateConstrained(op, std::move(constraints));
    }
    op->Apply(source, target);
    return target;
  }
};
} // namespace

TEST_CASE("a constrained projection preserves the moments of the target's "
          "order for every integration and mass matrix",
          "[constrained][preserved]")
{
  const Spaces s;
  const pcms::MonteCarlo samples{4, 17};
  std::vector<std::pair<const char*, pcms::ProjectionOptions>> cases;
  cases.emplace_back("Gauss", pcms::ProjectionOptions{});
  cases.emplace_back("Monte Carlo",
                     pcms::ProjectionOptions{.integration = samples});
  cases.emplace_back(
    "Monte Carlo without a control variate",
    pcms::ProjectionOptions{.integration = samples,
                            .control_variate = pcms::NoControlVariate{}});
  cases.emplace_back(
    "lumped",
    pcms::ProjectionOptions{.integration = samples,
                            .mass = {.type = pcms::MassMatrixType::Lumped}});
  cases.emplace_back("sampled mass",
                     pcms::ProjectionOptions{.integration = samples,
                                             .mass = {.integration = samples}});
  cases.emplace_back(
    "independent sampled mass",
    pcms::ProjectionOptions{.integration = samples,
                            .mass = {.integration = pcms::MonteCarlo{4, 99}}});
  for (const auto& [name, options] : cases) {
    CAPTURE(name);
    const auto target = s.Project(options, {pcms::Moments{}});
    CHECK(pcms::MomentError(s.source, target) < 1e-12);
  }
  // degree 2: the monomials the target does not reproduce are interpolated
  const auto quadratic =
    s.Project({.integration = samples}, {pcms::Moments{2}});
  CHECK(pcms::MomentError(s.source, quadratic, pcms::Moments{2}) < 1e-12);
  // none
  const auto plain = s.Project(
    {.integration = samples, .control_variate = pcms::NoControlVariate{}});
  CHECK(pcms::MomentError(s.source, plain) > 1e-6);
}

TEST_CASE("the exact moments of a Monte Carlo projection leave the remainder "
          "to the samples",
          "[constrained][preserved][monte_carlo]")
{
  const Spaces s;
  const auto reference = s.Project({.integration = pcms::Intersection{}});
  const pcms::L2Integral norm(s.target_space);
  std::vector<Real> errors;
  for (const int samples : {4, 64, 1024}) {
    CAPTURE(samples);
    const auto split =
      s.Project({.integration = pcms::MonteCarlo{samples}}, {pcms::Moments{}});
    const auto control = s.Project({.integration = pcms::MonteCarlo{samples}});
    errors.push_back(norm.NormDifference(split, reference));
    CHECK(errors.back() <=
          norm.NormDifference(control, reference) * (1 + 1e-6));
  }
  // the remainder converges as 1 / sqrt(N)
  CAPTURE(errors[0], errors[1], errors[2]);
  CHECK(errors[1] < errors[0] / 2);
  CHECK(errors[2] < errors[1] / 2);
}

TEST_CASE("a constrained projection preserves the moments of each component",
          "[constrained][preserved]")
{
  Omega_h::Library lib;
  auto source_mesh = pcms::test::BuildSquareMesh(lib, 5);
  auto target_mesh = pcms::test::BuildSquareMesh(lib, 3);
  const auto options =
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH};
  const auto source_space =
    pcms::CreateLagrangeSpace(pcms::omega_h::CreateGeometry(
                                source_mesh, pcms::detail::DeferredCartesian()),
                              1, 2, options);
  const auto target_space =
    pcms::CreateLagrangeSpace(pcms::omega_h::CreateGeometry(
                                target_mesh, pcms::detail::DeferredCartesian()),
                              1, 2, options);
  auto source = source_space->CreateFunction<Real>();
  pcms::Interpolate(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x, const pcms::AnalyticValue& v) {
      v(0) = Kokkos::exp(x(0)) * x(1);
      v(1) = Kokkos::sin(3 * x(1)) + x(0);
    },
    source);
  auto target = target_space->CreateFunction<Real>();
  pcms::CreateConstrained(
    pcms::CreateProjection(source_space, target_space,
                           {.integration = pcms::MonteCarlo{4}}),
    {pcms::Moments{}})
    ->Apply(source, target);
  CHECK(pcms::MomentError(source, target) < 1e-12);
}

TEST_CASE("a constrained projection preserves given functions of the target "
          "space",
          "[constrained][preserved]")
{
  Omega_h::Library lib;
  auto source_mesh = pcms::test::BuildSquareMesh(lib, 5);
  auto target_mesh = pcms::test::BuildSquareMesh(lib, 4);
  const auto source_space = pcms::test::MakeP1Space(source_mesh);
  const auto target_space = pcms::test::MakeP0Space(target_mesh);
  auto source = source_space->CreateFunction<Real>();
  pcms::Interpolate(Smooth, source);
  auto region = std::make_shared<pcms::Function<Real>>(
    target_space->CreateFunction<Real>());
  pcms::Interpolate(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
      return x(0) < 0.5 && x(1) > 0.25 ? 1.0 : 0.0;
    },
    *region);
  auto target = target_space->CreateFunction<Real>();
  pcms::CreateConstrained(
    pcms::CreateProjection(source_space, target_space,
                           {.integration = pcms::MonteCarlo{2}}),
    {pcms::PreservedFunctions{.functions = {region}}})
    ->Apply(source, target);
  const Real expected =
    pcms::L2Integral(source_space, target_space).Inner(source, *region);
  CHECK(pcms::L2Integral(target_space).Inner(target, *region) ==
        Catch::Approx(expected).epsilon(1e-12));
  // linearly dependent functions
  CHECK_THROWS_WITH(
    pcms::CreateConstrained(
      pcms::CreateProjection(source_space, target_space),
      {pcms::PreservedFunctions{.functions = {region, region}}}),
    Catch::Matchers::ContainsSubstring("linearly dependent"));
}

TEST_CASE("a constrained projection of an analytic source preserves the "
          "moments of its source_integration",
          "[constrained][preserved]")
{
  Omega_h::Library lib;
  auto mesh = pcms::test::BuildSquareMesh(lib, 3);
  const auto space = pcms::test::MakeP1Space(mesh);
  const auto f_space = pcms::CreateAnalyticSpace(space->GetCoordinateSystem());
  const auto f = f_space->CreateFunction("f", Smooth);
  // an analytic source has no rule of its own
  CHECK_THROWS_WITH(
    pcms::CreateConstrained(pcms::CreateProjection(f_space, space),
                            {pcms::Moments{}}),
    Catch::Matchers::ContainsSubstring("source_integration"));
  auto target = space->CreateFunction<Real>();
  pcms::CreateConstrained(
    pcms::CreateProjection(f_space, space,
                           {.integration = pcms::MonteCarlo{4}}),
    {pcms::Moments{.degree = 0, .source_integration = pcms::Gauss{2}}})
    ->Apply(f, target);
  const auto gauss = pcms::CreateGaussQuadrature(space->GetGeometry(), 2);
  auto one = space->CreateFunction<Real>();
  pcms::detail::Const(Real(1), one);
  CHECK(pcms::L2Integral(space).Apply(target) ==
        Catch::Approx(pcms::L2Integral(space, f_space, gauss).Inner(one, f))
          .epsilon(1e-12));
}

TEST_CASE("a projection checks its control-variate operator",
          "[projection][control_variate]")
{
  const Spaces s;
  CHECK_THROWS_WITH(
    pcms::CreateProjection(s.source_space, s.target_space,
                           {.control_variate = pcms::CreateInterpolator<Real>(
                              s.target_space, s.target_space)}),
    Catch::Matchers::ContainsSubstring("from the source onto the target"));
}
