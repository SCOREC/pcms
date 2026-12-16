#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/detail/field_ops.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/constrained.hpp>
#include <pcms/transfer/copy.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/transfer/projection.hpp>
#include "field_test_utils.hpp"
#include <algorithm>
#include <cmath>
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

// the smallest and the largest coefficient of f
std::pair<Real, Real> Bounds(const pcms::Function<Real>& f)
{
  const auto values = f.GetDOFHolderDataHost().GetValues();
  std::pair<Real, Real> bounds{values(0, 0), values(0, 0)};
  for (std::size_t i = 0; i < values.extent(0); ++i) {
    bounds.first = std::min(bounds.first, values(i, 0));
    bounds.second = std::max(bounds.second, values(i, 0));
  }
  return bounds;
}

// the largest residual of the least-squares fit of a + b x + c y to the
// coefficients of the P1 function f
Real AffineFitResidual(const pcms::Function<Real>& f)
{
  const auto x = pcms::test::CopyCoordinatesToHost(
    f.GetLayout().GetDOFHolderCoordinates().GetValues());
  const auto v = f.GetDOFHolderDataHost().GetValues();
  // normal equations of the fit, solved by Cramer's rule
  Real m[3][3] = {};
  Real r[3] = {};
  for (std::size_t i = 0; i < v.extent(0); ++i) {
    const Real phi[3] = {1, x(i, 0), x(i, 1)};
    for (int a = 0; a < 3; ++a) {
      r[a] += phi[a] * v(i, 0);
      for (int b = 0; b < 3; ++b) {
        m[a][b] += phi[a] * phi[b];
      }
    }
  }
  const auto det = [](const Real(&k)[3][3]) {
    return k[0][0] * (k[1][1] * k[2][2] - k[1][2] * k[2][1]) -
           k[0][1] * (k[1][0] * k[2][2] - k[1][2] * k[2][0]) +
           k[0][2] * (k[1][0] * k[2][1] - k[1][1] * k[2][0]);
  };
  Real c[3];
  for (int a = 0; a < 3; ++a) {
    Real k[3][3];
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        k[i][j] = j == a ? r[i] : m[i][j];
      }
    }
    c[a] = det(k) / det(m);
  }
  Real residual = 0;
  for (std::size_t i = 0; i < v.extent(0); ++i) {
    residual = std::max(
      residual, std::abs(c[0] + c[1] * x(i, 0) + c[2] * x(i, 1) - v(i, 0)));
  }
  return residual;
}

} // namespace

TEST_CASE("one-off projection uses the default projection operator",
          "[projection]")
{
  const Spaces s;
  const auto expected = s.Project();
  auto target = s.target_space->CreateFunction<Real>();
  pcms::Project(s.source, target);
  CHECK(pcms::detail::MaxDifference(target, expected) < 1e-12);
}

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

TEST_CASE("a constrained interpolation has an exact total",
          "[constrained][preserved]")
{
  const Spaces s;
  std::shared_ptr<const pcms::TransferOperator<Real>> interpolator =
    pcms::CreateInterpolator<Real>(s.source_space, s.target_space);
  const auto constrained =
    pcms::CreateConstrained(interpolator, {pcms::Moments{0}});
  CHECK(constrained->GetProperties().preserves.size() == 1);
  CHECK_FALSE(constrained->GetProperties().bounded);
  auto plain = s.target_space->CreateFunction<Real>();
  auto target = s.target_space->CreateFunction<Real>();
  interpolator->Apply(s.source, plain);
  constrained->Apply(s.source, target);
  CHECK(pcms::MomentError(s.source, plain, pcms::Moments{0}) > 1e-6);
  CHECK(pcms::MomentError(s.source, target, pcms::Moments{0}) < 1e-12);
  // the L2 correction of the total is a constant
  auto shift = s.target_space->CreateFunction<Real>();
  pcms::detail::LinearSum(Real(1), target, Real(-1), plain, shift);
  const auto [low, high] = Bounds(shift);
  CHECK(std::abs(low) > 1e-6);
  CHECK(high - low < 1e-12);
}

TEST_CASE("a lumped projection with an exact right-hand side holds the total "
          "within the bounds, and the constraint is skipped",
          "[constrained][preserved]")
{
  const Spaces s;
  std::shared_ptr<const pcms::TransferOperator<Real>> lumped =
    pcms::CreateProjection(s.source_space, s.target_space,
                           {.integration = pcms::Intersection{},
                            .mass = {.type = pcms::MassMatrixType::Lumped}});
  const auto& properties = lumped->GetProperties();
  REQUIRE(properties.preserves.size() == 1);
  CHECK(std::get<pcms::Moments>(properties.preserves[0]).degree == 0);
  CHECK(properties.bounded);
  const auto constrained = pcms::CreateConstrained(lumped, {pcms::Moments{0}});
  CHECK(constrained->GetProperties().bounded);
  auto plain = s.target_space->CreateFunction<Real>();
  auto target = s.target_space->CreateFunction<Real>();
  lumped->Apply(s.source, plain);
  constrained->Apply(s.source, target);
  CHECK_THAT(pcms::detail::MaxDifference(target, plain),
             Catch::Matchers::WithinAbs(0.0, pcms::test::ExactTol));
  CHECK(pcms::MomentError(s.source, target, pcms::Moments{0}) < 1e-12);
  const auto [source_low, source_high] = Bounds(s.source);
  const auto [low, high] = Bounds(target);
  CHECK(low >= source_low);
  CHECK(high <= source_high);
  // the first moments are not held: the stage runs
  CHECK_FALSE(pcms::CreateConstrained(lumped, {pcms::Moments{}})
                ->GetProperties()
                .bounded);
}

TEST_CASE("a constrained projection corrects by the moments' functions, the "
          "L2-orthogonal correction",
          "[constrained][preserved]")
{
  const Spaces s;
  const pcms::MonteCarlo samples{4, 17};
  std::vector<std::pair<const char*, pcms::ProjectionOptions>> cases;
  cases.emplace_back("consistent", pcms::ProjectionOptions{});
  cases.emplace_back(
    "lumped",
    pcms::ProjectionOptions{.integration = samples,
                            .mass = {.type = pcms::MassMatrixType::Lumped}});
  cases.emplace_back("sampled mass",
                     pcms::ProjectionOptions{.integration = samples,
                                             .mass = {.integration = samples}});
  for (const auto& [name, options] : cases) {
    CAPTURE(name);
    const auto plain = s.Project(options);
    const auto target = s.Project(options, {pcms::Moments{}});
    CHECK(pcms::MomentError(s.source, target) < 1e-12);
    // x - T u is in span{1, x, y}
    auto correction = s.target_space->CreateFunction<Real>();
    pcms::detail::LinearSum(Real(1), target, Real(-1), plain, correction);
    CHECK(AffineFitResidual(correction) < 1e-12);
  }
}

TEST_CASE("the transpose of a constrained transfer is its adjoint",
          "[constrained][preserved][adjoint]")
{
  const Spaces s;
  auto x = s.source_space->CreateFunction<Real>();
  pcms::Interpolate(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& p) {
      return Kokkos::sin(37 * p(0)) * Kokkos::cos(23 * p(1));
    },
    x);
  auto y = s.target_space->CreateFunction<Real>();
  pcms::Interpolate(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& p) {
      return Kokkos::cos(11 * p(0) + 5 * p(1)) + p(0);
    },
    y);
  std::vector<
    std::pair<const char*, std::shared_ptr<const pcms::TransferOperator<Real>>>>
    transfers;
  transfers.emplace_back(
    "projection", pcms::CreateProjection(s.source_space, s.target_space));
  transfers.emplace_back("interpolation", pcms::CreateInterpolator<Real>(
                                            s.source_space, s.target_space));
  for (const auto& [name, transfer] : transfers) {
    CAPTURE(name);
    const auto constrained =
      pcms::CreateConstrained(transfer, {pcms::Moments{}});
    REQUIRE(constrained->SupportsTranspose());
    auto cx = s.target_space->CreateFunction<Real>();
    auto cty = s.source_space->CreateFunction<Real>();
    constrained->Apply(x, cx);
    constrained->ApplyTranspose(y, cty);
    const Real lhs = pcms::detail::DotProd(cx, y);
    const Real rhs = pcms::detail::DotProd(x, cty);
    CHECK_THAT(lhs,
               Catch::Matchers::WithinAbs(rhs, 1e-12 * (1 + std::abs(rhs))));
  }
}

TEST_CASE("joint constraints hold together; a second stage holds its own",
          "[constrained][preserved]")
{
  const Spaces s;
  auto region = std::make_shared<pcms::Function<Real>>(
    s.target_space->CreateFunction<Real>());
  pcms::Interpolate(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
      return x(0) < 0.5 ? 1.0 : 0.0;
    },
    *region);
  const pcms::LinearConstraint total = pcms::Moments{0};
  const pcms::LinearConstraint in_region =
    pcms::PreservedFunctions{.functions = {region}};
  std::shared_ptr<const pcms::TransferOperator<Real>> interpolator =
    pcms::CreateInterpolator<Real>(s.source_space, s.target_space);
  const auto joint = pcms::CreateConstrained(interpolator, {total, in_region});
  const auto stacked = pcms::CreateConstrained(
    pcms::CreateConstrained(interpolator, {total}), {in_region});
  CHECK(joint->GetProperties().preserves.size() == 2);
  REQUIRE(stacked->GetProperties().preserves.size() == 1);
  CHECK(std::holds_alternative<pcms::PreservedFunctions>(
    stacked->GetProperties().preserves[0]));
  const Real expected =
    pcms::L2Integral(s.source_space, s.target_space).Inner(s.source, *region);
  const pcms::L2Integral on_target(s.target_space);
  auto target = s.target_space->CreateFunction<Real>();
  joint->Apply(s.source, target);
  CHECK(pcms::MomentError(s.source, target, pcms::Moments{0}) < 1e-12);
  CHECK(on_target.Inner(target, *region) ==
        Catch::Approx(expected).epsilon(1e-12));
  stacked->Apply(s.source, target);
  CHECK(on_target.Inner(target, *region) ==
        Catch::Approx(expected).epsilon(1e-12));
  CHECK(pcms::MomentError(s.source, target, pcms::Moments{0}) > 1e-10);
}

TEST_CASE("a constraint needs a source_integration across different domains",
          "[constrained][preserved]")
{
  Spaces s;
  auto half_mesh =
    Omega_h::build_box(s.lib.world(), OMEGA_H_SIMPLEX, 0.5, 1.0, 0.0, 2, 3, 0);
  const auto half = pcms::test::MakeP1Space(half_mesh);
  std::shared_ptr<const pcms::TransferOperator<Real>> interpolator =
    pcms::CreateInterpolator<Real>(s.source_space, half);
  CHECK_THROWS_WITH(pcms::CreateConstrained(interpolator, {pcms::Moments{0}}),
                    Catch::Matchers::ContainsSubstring("different domains"));
  CHECK_NOTHROW(pcms::CreateConstrained(
    interpolator,
    {pcms::Moments{.degree = 0, .source_integration = pcms::Gauss{2}}}));
}

TEST_CASE("the properties of interpolations, copies and projections",
          "[constrained][properties]")
{
  const Spaces s;
  CHECK(pcms::CreateInterpolator<Real>(s.source_space, s.target_space)
          ->GetProperties()
          .bounded);
  CHECK_FALSE(pcms::CreateInterpolator<Real>(
                s.source_space, s.target_space,
                {.mode = pcms::OutOfBoundsMode::FILL, .fill_value = -1.0})
                ->GetProperties()
                .bounded);
  const auto copy = pcms::CreateCopy<Real>(s.target_space, s.target_space);
  CHECK(copy->GetProperties().bounded);
  CHECK(copy->GetProperties().preserves.size() == 1);
  for (const auto& options :
       {pcms::ProjectionOptions{},
        pcms::ProjectionOptions{.integration = pcms::Intersection{}},
        pcms::ProjectionOptions{
          .integration = pcms::MonteCarlo{4},
          .mass = {.type = pcms::MassMatrixType::Lumped}}}) {
    const auto projection =
      pcms::CreateProjection(s.source_space, s.target_space, options);
    CHECK(projection->GetProperties().preserves.empty());
    CHECK_FALSE(projection->GetProperties().bounded);
  }
}
