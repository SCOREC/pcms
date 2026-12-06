#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <Kokkos_Core.hpp>
#include <Omega_h_library.hpp>
#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/configuration.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/coordinate_map.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#ifdef PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION
#include <pcms/backends/point_cloud/geometry.hpp>
#endif
#include "field_test_utils.hpp"
#include <cstddef>
#include <numbers>
#include <utility>
#include <vector>

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using pcms::LO;
using pcms::Real;
using pcms::ValueBasis;

namespace
{

// component c of a quadratic, exact in P2
KOKKOS_INLINE_FUNCTION Real Quadratic(Real x, Real y, int c)
{
  return 1.0 + c + 2.0 * x - (3.0 + c) * y + x * y + 0.5 * x * x;
}

KOKKOS_INLINE_FUNCTION Real Linear(Real x, Real y, int c)
{
  return 1.0 + c + 2.0 * x - (3.0 + c) * y;
}

pcms::Function<Real> CreateQuadratic(
  std::shared_ptr<const pcms::CoordinateSystem> system, int num_components)
{
  return pcms::CreateAnalyticFunction(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x, const pcms::AnalyticValue& v) {
      for (size_t c = 0; c < v.extent(0); ++c) {
        v(c) = Quadratic(x(0), x(1), static_cast<int>(c));
      }
    },
    std::move(system), {}, num_components);
}

pcms::Function<Real> CreateLinear(
  std::shared_ptr<const pcms::CoordinateSystem> system, int num_components)
{
  return pcms::CreateAnalyticFunction(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x, const pcms::AnalyticValue& v) {
      for (size_t c = 0; c < v.extent(0); ++c) {
        v(c) = Linear(x(0), x(1), static_cast<int>(c));
      }
    },
    std::move(system), {}, num_components);
}

// `g` holds f at the DOF holders of its space
template <typename F>
void CheckAtHolders(const pcms::Function<Real>& g, F f, Real tol)
{
  const auto coords = pcms::test::CopyCoordinatesToHost(
    g.GetLayout().GetDOFHolderCoordinates().GetValues());
  const auto values = g.GetDOFHolderDataHost().GetValues();
  REQUIRE(values.extent(0) == coords.extent(0));
  for (size_t i = 0; i < coords.extent(0); ++i) {
    for (size_t c = 0; c < values.extent(1); ++c) {
      CAPTURE(i, c, coords(i, 0), coords(i, 1));
      REQUIRE_THAT(values(i, c),
                   WithinAbs(f(coords, i, static_cast<int>(c)), tol));
    }
  }
}

void CheckQuadraticAtHolders(const pcms::Function<Real>& g)
{
  CheckAtHolders(
    g,
    [](const auto& x, size_t i, int c) {
      return Quadratic(x(i, 0), x(i, 1), c);
    },
    pcms::test::ExactTol);
}

void CheckLinearAtHolders(const pcms::Function<Real>& g, Real tol)
{
  CheckAtHolders(
    g,
    [](const auto& x, size_t i, int c) { return Linear(x(i, 0), x(i, 1), c); },
    tol);
}

void Interpolate(const pcms::Function<Real>& f, pcms::Function<Real>& g)
{
  pcms::CreateInterpolator(f.GetSpacePtr(), g.GetSpacePtr())->Apply(f, g);
}

// Linear + t, a scalar
struct Shifted
{
  Real t = 0;

  KOKKOS_FUNCTION Real operator()(const pcms::AnalyticPoint& x) const
  {
    return Linear(x(0), x(1), 0) + t;
  }
};

// scale * Quadratic in every component; not default-constructible
struct ScaledQuadratic
{
  explicit ScaledQuadratic(Real s) : scale(s) {}

  Real scale;

  KOKKOS_FUNCTION void operator()(const pcms::AnalyticPoint& x,
                                  const pcms::AnalyticValue& v) const
  {
    for (size_t c = 0; c < v.extent(0); ++c) {
      v(c) = scale * Quadratic(x(0), x(1), static_cast<int>(c));
    }
  }
};

std::shared_ptr<const pcms::FunctionSpace> CreateGridSpace(int num_components)
{
  pcms::UniformGrid<2> grid;
  grid.bot_left = {-1.0, 0.5};
  grid.edge_length = {2.0, 1.0};
  grid.divisions = {4, 3};
  return pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(grid, pcms::csys::CreateCartesian(2)), 1,
    num_components);
}

ValueBasis CylindricalVector(pcms::ComponentScaling scaling)
{
  return {pcms::csys::CreateCylindricalRThetaZ(), scaling,
          pcms::values::Vector};
}

} // namespace

TEST_CASE("An analytic function holds no values and evaluates at any point")
{
  const auto f = CreateQuadratic(pcms::csys::CreateCartesian(2), 2);
  REQUIRE(f.GetLayout().GetNumDofHolder() == 0);
  REQUIRE(f.GetLayout().GetNumComponents() == 2);
  REQUIRE(f.GetData().GetDOFAccess() == nullptr);
  REQUIRE_THROWS_WITH(f.GetDOFHolderData(), ContainsSubstring("no DOFAccess"));

  const std::vector<Real> points{0.25, -3.0, 1e3, 7.5};
  const auto evaluator = f.GetSpace().CreatePointEvaluator<Real>(
    pcms::test::Bind(*f.GetSpace().GetGeometry(), points));
  const auto host = pcms::test::EvaluateToHost(*evaluator, f, ValueBasis{}, 2);
  for (std::size_t p = 0; p < 2; ++p) {
    for (int c = 0; c < 2; ++c) {
      REQUIRE_THAT(
        host(p, c),
        WithinAbs(Quadratic(points[2 * p], points[2 * p + 1], c), 1e-9));
    }
  }
}

TEST_CASE("An analytic function reduces periodic coordinates into "
          "[-length / 2, length / 2)")
{
  const auto f = pcms::CreateAnalyticFunction(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return x(1); },
    pcms::csys::CreateCylindricalRThetaZ());
  const std::vector<Real> points{1.0, 4.0, 0.0, 1.0, -0.5, 0.0};
  const auto evaluator = f.GetSpace().CreatePointEvaluator<Real>(
    pcms::test::Bind(*f.GetSpace().GetGeometry(), points));
  const auto host = pcms::test::EvaluateToHost(*evaluator, f, ValueBasis{});
  REQUIRE_THAT(host(0, 0), WithinAbs(4.0 - 2 * std::numbers::pi, 1e-14));
  REQUIRE_THAT(host(1, 0), WithinAbs(-0.5, 1e-14));
}

TEST_CASE("An analytic function interpolates onto Omega_h Lagrange spaces")
{
  auto lib = Omega_h::Library{};
  auto mesh = pcms::test::BuildSquareMesh(lib, 3);
  const int num_components = GENERATE(1, 2);
  const auto geometry =
    pcms::omega_h::CreateGeometry(mesh, pcms::csys::CreateCartesian(2));
  const auto f =
    CreateQuadratic(geometry->GetCoordinateSystem(), num_components);

  SECTION("P1, Omega_h backend")
  {
    auto g = pcms::CreateLagrangeSpace(
               geometry, 1, num_components,
               pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH})
               ->CreateFunction<Real>("g");
    Interpolate(f, g);
    CheckQuadraticAtHolders(g);
  }
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
  SECTION("P2, MeshFields backend")
  {
    auto g =
      pcms::CreateLagrangeSpace(
        geometry, 2, num_components,
        pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::MeshFields})
        ->CreateFunction<Real>("g");
    Interpolate(f, g);
    CheckQuadraticAtHolders(g);
  }
#endif
}

TEST_CASE("An analytic function interpolates onto a uniform grid")
{
  pcms::UniformGrid<2> grid;
  grid.bot_left = {-1.0, 0.5};
  grid.edge_length = {2.0, 1.0};
  // more points than a small host batch
  const auto divisions = GENERATE(3, 20);
  grid.divisions = {divisions + 1, divisions};
  const int num_components = GENERATE(1, 3);
  const auto space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(grid, pcms::csys::CreateCartesian(2)), 1,
    num_components);
  auto g = space->CreateFunction<Real>("g");
  Interpolate(CreateQuadratic(space->GetCoordinateSystem(), num_components), g);
  CheckQuadraticAtHolders(g);
}

#ifdef PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION
TEST_CASE("An analytic function interpolates onto a point cloud")
{
  std::vector<Real> sites;
  for (int j = 0; j < 5; ++j) {
    for (int i = 0; i < 5; ++i) {
      sites.push_back(0.25 * i);
      sites.push_back(0.2 * j - 0.3);
    }
  }
  const auto space =
    pcms::CreatePolynomialReconstructionSpace(pcms::point_cloud::CreateGeometry(
      pcms::CoordinateView<pcms::HostMemorySpace>(
        pcms::csys::CreateCartesian(2),
        pcms::Rank2View<Real, pcms::HostMemorySpace>(sites.data(), 25, 2))));
  auto g = space->CreateFunction<Real>("g");
  Interpolate(CreateQuadratic(space->GetCoordinateSystem(), 1), g);
  CheckQuadraticAtHolders(g);
}
#endif

#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
TEST_CASE("An analytic function projects onto Omega_h Lagrange spaces")
{
  auto lib = Omega_h::Library{};
  auto mesh = pcms::test::BuildSquareMesh(lib, 3);
  const auto geometry =
    pcms::omega_h::CreateGeometry(mesh, pcms::csys::CreateCartesian(2));
  const int num_components = GENERATE(1, 2);
  // P1 holds a linear function; P0 its cell means, its values at the
  // centroids
  const int order = GENERATE(0, 1);
  auto g = pcms::CreateLagrangeSpace(
             geometry, order, num_components,
             pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH})
             ->CreateFunction<Real>("g");
  const auto f = CreateLinear(geometry->GetCoordinateSystem(), num_components);
  pcms::CreateProjection(f.GetSpacePtr(), g.GetSpacePtr())->Apply(f, g);
  if (order == 1) {
    const pcms::L2Integral integral(g.GetSpacePtr(), f.GetSpacePtr());
    CHECK(integral.Distance(g, f) < 1e-10);
  } else {
    CheckLinearAtHolders(g, 1e-10);
  }
}
#endif

TEST_CASE("An analytic function reaches a target in another coordinate system "
          "through a mapped space")
{
  auto lib = Omega_h::Library{};
  auto mesh = pcms::test::BuildUnitCube(lib, 2);
  const auto cylindrical = pcms::csys::CreateCylindricalRThetaZ();
  const auto space = pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(mesh, cylindrical), 1, 3,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
  // (-y, x, z) has the physical cylindrical components (0, R, Z)
  const auto cartesian = pcms::csys::CreateCartesian(3);
  const auto f = pcms::CreateAnalyticFunction(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x, const pcms::AnalyticValue& v) {
      v(0) = -x(1);
      v(1) = x(0);
      v(2) = x(2);
    },
    cartesian,
    ValueBasis{cartesian, pcms::ComponentScaling::Physical,
               pcms::values::Vector},
    3);
  auto g = space->CreateFunction<Real>(
    "g", CylindricalVector(pcms::ComponentScaling::Physical));
  pcms::CreateInterpolator(
    pcms::CreateMappedSpace(f.GetSpacePtr(),
                            pcms::CreateCylindricalToCartesian()),
    space)
    ->Apply(f, g);
  CheckAtHolders(
    g,
    [](const auto& x, size_t i, int c) {
      return c == 0 ? 0.0 : (c == 1 ? x(i, 0) : x(i, 2));
    },
    1e-12);
}

TEST_CASE("An analytic function's values are converted to the target's basis")
{
  pcms::UniformGrid<3> grid;
  grid.bot_left = {1.0, 0.0, 0.0};
  grid.edge_length = {1.0, 1.0, 1.0};
  grid.divisions = {2, 2, 2};
  const auto cylindrical = pcms::csys::CreateCylindricalRThetaZ();
  const auto space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(grid, cylindrical), 1, 3);
  // natural components (1, 1, 1) are the physical (1, R, 1)
  const auto f = pcms::CreateAnalyticFunction(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/,
                  const pcms::AnalyticValue& v) {
      for (size_t c = 0; c < v.extent(0); ++c) {
        v(c) = 1.0;
      }
    },
    cylindrical, CylindricalVector(pcms::ComponentScaling::Natural), 3);
  auto g = space->CreateFunction<Real>(
    "g", CylindricalVector(pcms::ComponentScaling::Physical));
  Interpolate(f, g);
  CheckAtHolders(
    g, [](const auto& x, size_t i, int c) { return c == 1 ? x(i, 0) : 1.0; },
    1e-12);
}

TEST_CASE("CreateAnalyticFunction validates its arguments")
{
  const auto plane = pcms::csys::CreateCartesian(2);
  const ValueBasis vector{plane, pcms::ComponentScaling::Physical,
                          pcms::values::Vector};
  const auto scalar = KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/)
  {
    return 0.0;
  };
  const auto zeros = KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/,
                                   const pcms::AnalyticValue& v)
  {
    for (size_t c = 0; c < v.extent(0); ++c) {
      v(c) = 0;
    }
  };
  REQUIRE_THROWS_WITH(pcms::CreateAnalyticFunction(scalar, nullptr),
                      ContainsSubstring("must not be null"));
  REQUIRE_THROWS_WITH(pcms::CreateAnalyticFunction(zeros, plane, {}, 0),
                      ContainsSubstring("must be positive"));
  REQUIRE_THROWS(pcms::CreateAnalyticFunction(zeros, plane, vector, 3));
  REQUIRE_NOTHROW(pcms::CreateAnalyticFunction(zeros, plane, vector, 2));
  REQUIRE_THROWS_WITH(pcms::CreateAnalyticFunction(scalar, plane, {}, 2),
                      ContainsSubstring("scalar of one component"));
  REQUIRE_THROWS_WITH(pcms::CreateAnalyticFunction(scalar, plane, vector, 2),
                      ContainsSubstring("scalar of one component"));
}

TEST_CASE("An analytic function evaluates values of its own type only")
{
  const auto f = CreateQuadratic(pcms::csys::CreateCartesian(2), 1);
  const std::vector<Real> points{0.5, 0.5};
  const auto bound = pcms::test::Bind(*f.GetSpace().GetGeometry(), points);
  REQUIRE_NOTHROW(f.GetSpace().CreatePointEvaluator<Real>(bound));
  REQUIRE_THROWS_WITH(f.GetSpace().CreatePointEvaluator<Real>(
                        bound, pcms::DifferentialOperator::Gradient),
                      ContainsSubstring("Gradient is not supported"));
  REQUIRE_THROWS_WITH(f.GetSpace().CreatePointEvaluator<float>(bound),
                      ContainsSubstring("value type"));
}

TEST_CASE("An analytic function's functor updates are seen by the next "
          "evaluation")
{
  const auto target = CreateGridSpace(1);
  const auto space =
    pcms::CreateAnalyticSpace<Shifted>(target->GetCoordinateSystem());
  auto f = space->CreateFunction(Shifted{.t = 0.0}, "f");
  auto g = target->CreateFunction<Real>("g");
  const auto interpolator = pcms::CreateInterpolator(space, target);
  for (const Real t : {0.0, 1.5, -2.0}) {
    pcms::AnalyticFunctor<Shifted>(f).t = t;
    REQUIRE(pcms::AnalyticFunctor<Shifted>(std::as_const(f)).t == t);
    interpolator->Apply(f, g);
    CheckAtHolders(
      g,
      [t](const auto& x, size_t i, int c) {
        return Linear(x(i, 0), x(i, 1), c) + t;
      },
      pcms::test::ExactTol);
  }
}

TEST_CASE("The functions of one analytic space share its interpolators")
{
  const auto target = CreateGridSpace(2);
  const auto space = pcms::CreateAnalyticSpace<ScaledQuadratic>(
    target->GetCoordinateSystem(), {}, 2);
  const auto interpolator = pcms::CreateInterpolator(space, target);
  for (const Real scale : {1.0, -2.0, 0.5}) {
    const auto f = space->CreateFunction(ScaledQuadratic(scale));
    REQUIRE(f.GetSpacePtr() == space);
    auto g = target->CreateFunction<Real>("g");
    interpolator->Apply(f, g);
    CheckAtHolders(
      g,
      [scale](const auto& x, size_t i, int c) {
        return scale * Quadratic(x(i, 0), x(i, 1), c);
      },
      1e-12);
  }
}

TEST_CASE("AnalyticFunctor needs a function of an analytic space of its "
          "functor type")
{
  const auto target = CreateGridSpace(1);
  auto f =
    pcms::CreateAnalyticSpace<ScaledQuadratic>(target->GetCoordinateSystem())
      ->CreateFunction(ScaledQuadratic(2.0));
  REQUIRE(pcms::AnalyticFunctor<ScaledQuadratic>(f).scale == 2.0);
  REQUIRE_THROWS_WITH(pcms::AnalyticFunctor<Shifted>(f),
                      ContainsSubstring("not of an analytic space"));
  auto g = target->CreateFunction<Real>("g");
  REQUIRE_THROWS_WITH(pcms::AnalyticFunctor<Shifted>(g),
                      ContainsSubstring("not of an analytic space"));
  REQUIRE_THROWS_WITH(pcms::AnalyticFunctor<Shifted>(std::as_const(g)),
                      ContainsSubstring("not of an analytic space"));
}

TEST_CASE("An analytic space creates a function of a default-constructed "
          "functor")
{
  const auto target = CreateGridSpace(1);
  const std::shared_ptr<const pcms::FunctionSpace> space =
    pcms::CreateAnalyticSpace<Shifted>(target->GetCoordinateSystem());
  auto f = space->CreateFunction<Real>("f");
  REQUIRE(pcms::AnalyticFunctor<Shifted>(f).t == 0.0);
  auto g = target->CreateFunction<Real>("g");
  pcms::CreateInterpolator(space, target)->Apply(f, g);
  CheckLinearAtHolders(g, pcms::test::ExactTol);
  REQUIRE_THROWS_WITH(space->CreateFunction<float>("f"),
                      ContainsSubstring("another value type"));
  REQUIRE_THROWS_WITH(
    pcms::CreateAnalyticSpace<ScaledQuadratic>(target->GetCoordinateSystem())
      ->CreateFunction<Real>("f"),
    ContainsSubstring("not default-constructible"));
}
