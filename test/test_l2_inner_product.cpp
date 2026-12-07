#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#include "field_test_utils.hpp"
#include <cmath>
#include <numbers>

using Catch::Approx;

TEST_CASE("L2Integral is exact for polynomials of the space",
          "[l2][quadrature]")
{
  Omega_h::Library lib;
  const int dim = GENERATE(2, 3);
  auto mesh = dim == 2 ? pcms::test::BuildSquareMesh(lib, 3)
                       : pcms::test::BuildUnitCube(lib, 2);
  const auto space = pcms::test::MakeP1Space(mesh);
  auto u = space->CreateFunction<pcms::Real>();
  auto v = space->CreateFunction<pcms::Real>();
  const auto x0 = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return x(0);
  };
  const auto linear = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return x(0) + x(1);
  };
  pcms::Interpolate(x0, u);
  pcms::Interpolate(linear, v);
  const pcms::L2Integral product(space, space);
  // int x (x + y) = 1/3 + 1/4 on the unit square and cube
  CHECK(product.Inner(u, v) == Approx(7.0 / 12.0).epsilon(1e-13));
  CHECK(product.Inner(u, u) == Approx(1.0 / 3.0).epsilon(1e-13));
  // |x - (x + y)|^2 = y^2
  CHECK(product.NormDifference(u, v) ==
        Approx(std::sqrt(1.0 / 3.0)).epsilon(1e-13));
  const pcms::L2Integral integral(space);
  CHECK(integral.Apply(v) == Approx(1.0).epsilon(1e-13));
  CHECK(integral.Norm(u) == Approx(std::sqrt(1.0 / 3.0)).epsilon(1e-13));
}

TEST_CASE("L2Integral pairs a function with a source on another mesh",
          "[l2][quadrature]")
{
  Omega_h::Library lib;
  auto coarse = pcms::test::BuildSquareMesh(lib, 2);
  auto fine = pcms::test::BuildSquareMesh(lib, 5);
  const auto coarse_space = pcms::test::MakeP1Space(coarse);
  const auto fine_space = pcms::test::MakeP1Space(fine);
  auto u = coarse_space->CreateFunction<pcms::Real>();
  auto v = fine_space->CreateFunction<pcms::Real>();
  const auto linear = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return 1 + x(0) - 2 * x(1);
  };
  pcms::Interpolate(linear, u);
  pcms::Interpolate(linear, v);
  const pcms::L2Integral product(coarse_space, fine_space);
  CHECK(product.NormDifference(u, v) < 1e-14);
  CHECK(product.Inner(u, v) == Approx(2.0 / 3.0).epsilon(1e-13)); // E[f^2]
  // a given quadrature must be on u's geometry
  CHECK_THROWS_AS(
    pcms::L2Integral(coarse_space, fine_space,
                     pcms::CreateGaussQuadrature(fine_space->GetGeometry(), 2)),
    pcms::pcms_error);
}

TEST_CASE(
  "L2Integral::NormDifference of nearly equal fields keeps its accuracy",
  "[l2][quadrature]")
{
  Omega_h::Library lib;
  auto mesh = pcms::test::BuildSquareMesh(lib, 3);
  const auto space = pcms::test::MakeP1Space(mesh);
  auto u = space->CreateFunction<pcms::Real>();
  auto v = space->CreateFunction<pcms::Real>();
  const pcms::Real offset = 1e4;
  const pcms::Real epsilon = 1e-6;
  const auto shifted = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return offset + x(0);
  };
  const auto perturbed = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return offset + x(0) + epsilon * x(1);
  };
  pcms::Interpolate(shifted, u);
  pcms::Interpolate(perturbed, v);
  const pcms::L2Integral product(space, space);
  const double exact = epsilon * std::sqrt(1.0 / 3.0);
  CHECK(product.NormDifference(u, v) == Approx(exact).epsilon(1e-6));
  // the expansion would not: |u|^2 - 2 u.v + |v|^2 is a difference of numbers
  // near 1e8 with a result near 1e-13
  const double expanded =
    product.Inner(u, u) - 2 * product.Inner(u, v) + product.Inner(v, v);
  CHECK(std::abs(expanded - exact * exact) > 1e-3 * exact * exact);
}

TEST_CASE("L2Integral of vector fields and of P0", "[l2][quadrature]")
{
  Omega_h::Library lib;
  auto mesh = pcms::test::BuildSquareMesh(lib, 3);
  const auto space = pcms::test::MakeP0Space(mesh);
  auto u = space->CreateFunction<pcms::Real>();
  const auto constant = KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/)
  {
    return 3.0;
  };
  pcms::Interpolate(constant, u);
  const pcms::L2Integral integral(space);
  CHECK(integral.Apply(u) == Approx(3.0).epsilon(1e-13));
  CHECK(integral.Norm(u) == Approx(3.0).epsilon(1e-13));
  const auto vector_space = pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(mesh, pcms::detail::DeferredCartesian()), 1,
    2, pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
  const pcms::L2Integral vector_integral(vector_space);
  auto w = vector_space->CreateFunction<pcms::Real>();
  const auto constant_vector = KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/,
                                             const pcms::AnalyticValue& v)
  {
    v(0) = 3.0;
    v(1) = 4.0;
  };
  pcms::Interpolate(constant_vector, w);
  CHECK(vector_integral.Norm(w) == Approx(5.0).epsilon(1e-13));
  CHECK_THROWS(vector_integral.Apply(w));
}

TEST_CASE("L2Integral pairs vectors and covectors through the metric",
          "[l2][quadrature]")
{
  // (R, theta, Z) in the unit cube; the same field in natural, physical and
  // Cartesian components
  Omega_h::Library lib;
  auto mesh = pcms::test::BuildUnitCube(lib, 4);
  const auto space = pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(mesh, pcms::csys::CreateCylindricalRThetaZ()),
    1, 3, pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
  const pcms::L2Integral integral(space);
  const auto norm = [&](pcms::ValueBasis basis, auto components) {
    auto f = space->CreateFunction<pcms::Real>("", std::move(basis));
    pcms::Interpolate(components, f);
    return integral.Norm(f);
  };
  const auto cartesian = pcms::csys::CreateCartesian(3);
  // the vector R e_theta: |v|^2 = R^2, whose integral is 1/4
  const pcms::Real vector = norm(
    {.scaling = pcms::ComponentScaling::Natural,
     .variance = pcms::values::Vector},
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/,
                  const pcms::AnalyticValue& v) {
      v(0) = 0;
      v(1) = 1;
      v(2) = 0;
    });
  CHECK(vector == Approx(0.5).epsilon(1e-2));
  CHECK(norm(
          {.scaling = pcms::ComponentScaling::Physical,
           .variance = pcms::values::Vector},
          KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                        const pcms::AnalyticValue& v) {
            v(0) = 0;
            v(1) = x(0);
            v(2) = 0;
          }) == Approx(vector).epsilon(1e-12));
  CHECK(norm(
          {.system = cartesian,
           .scaling = pcms::ComponentScaling::Physical,
           .variance = pcms::values::Vector},
          KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                        const pcms::AnalyticValue& v) {
            v(0) = -x(0) * Kokkos::sin(x(1));
            v(1) = x(0) * Kokkos::cos(x(1));
            v(2) = 0;
          }) == Approx(vector).epsilon(1e-2));
  // the gradient of R theta: |grad|^2 = theta^2 + 1, whose integral is 2/3
  const pcms::Real gradient = norm(
    {.scaling = pcms::ComponentScaling::Natural,
     .variance = pcms::values::Covector},
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x, const pcms::AnalyticValue& v) {
      v(0) = x(1);
      v(1) = x(0);
      v(2) = 0;
    });
  CHECK(gradient == Approx(std::sqrt(2.0 / 3.0)).epsilon(1e-2));
  CHECK(norm(
          {.scaling = pcms::ComponentScaling::Physical,
           .variance = pcms::values::Covector},
          KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                        const pcms::AnalyticValue& v) {
            v(0) = x(1);
            v(1) = 1;
            v(2) = 0;
          }) == Approx(gradient).epsilon(1e-12));
  CHECK(norm(
          {.system = cartesian,
           .scaling = pcms::ComponentScaling::Physical,
           .variance = pcms::values::Covector},
          KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                        const pcms::AnalyticValue& v) {
            v(0) = x(1) * Kokkos::cos(x(1)) - Kokkos::sin(x(1));
            v(1) = x(1) * Kokkos::sin(x(1)) + Kokkos::cos(x(1));
            v(2) = 0;
          }) == Approx(gradient).epsilon(1e-2));
}

TEST_CASE("L2Integral of a field of an evaluate-only space", "[l2][quadrature]")
{
  pcms::UniformGrid<1> grid;
  grid.bot_left = {0.0};
  grid.edge_length = {1.0};
  grid.divisions = {8};
  const auto geometry =
    pcms::uniform_grid::CreateGeometry(grid, pcms::csys::CreateCartesian(1));
  const auto spline = pcms::CreateSplineSpace(geometry);
  auto f = spline->CreateFunction<pcms::Real>();
  const auto quadratic = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return x(0) * x(0);
  };
  pcms::Interpolate(quadratic, f);
  const pcms::L2Integral integral(spline, nullptr,
                                  pcms::CreateGaussQuadrature(geometry, 6));
  CHECK(integral.Norm(f) == Approx(std::sqrt(0.2)).epsilon(1e-12));
  CHECK(integral.Apply(f) == Approx(1.0 / 3.0).epsilon(1e-12));
}

TEST_CASE("L2Integral::Measure is the physical measure of the domain",
          "[l2][quadrature]")
{
  Omega_h::Library lib;
  auto mesh = pcms::test::BuildSquareMesh(lib, 3);
  CHECK(pcms::L2Integral(pcms::test::MakeP1Space(mesh)).Measure() ==
        Approx(1.0).epsilon(1e-13));
  // R in [1, 2], theta in [0, pi/2], Z in [0, 1]: int R dR dtheta dZ = 3 pi/4
  pcms::UniformGrid<3> grid;
  grid.bot_left = {1.0, 0.0, 0.0};
  grid.edge_length = {1.0, std::numbers::pi / 2, 1.0};
  grid.divisions = {3, 4, 2};
  const auto cylindrical =
    pcms::CreateLagrangeSpace(pcms::uniform_grid::CreateGeometry(
                                grid, pcms::csys::CreateCylindricalRThetaZ()),
                              1, 1);
  CHECK(pcms::L2Integral(cylindrical).Measure() ==
        Approx(3 * std::numbers::pi / 4).epsilon(1e-13));
}

TEST_CASE("L2Integral::RMS of a difference", "[l2][quadrature]")
{
  Omega_h::Library lib;
  auto mesh = pcms::test::BuildSquareMesh(lib, 3);
  const auto space = pcms::test::MakeP1Space(mesh);
  const pcms::L2Integral integral(space);
  auto u = space->CreateFunction<pcms::Real>();
  auto v = space->CreateFunction<pcms::Real>();
  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return 1 + x(0) - x(1); },
      u),
    u);
  CHECK(integral.RMS(u, u) == 0.0);
  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return 4 + x(0) - x(1); },
      v),
    v);
  CHECK(integral.RMS(u, v) == Approx(3.0).epsilon(1e-13));
  // the difference 2x: RMS = sqrt(int 4 x^2) = 2 / sqrt(3)
  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return 1 - x(0) - x(1); },
      v),
    v);
  CHECK(integral.RMS(u, v) == Approx(2.0 / std::sqrt(3.0)).epsilon(1e-13));
}

TEST_CASE("MomentError compares the moments of two functions",
          "[l2][quadrature]")
{
  Omega_h::Library lib;
  auto mesh = pcms::test::BuildSquareMesh(lib, 3);
  const auto space = pcms::test::MakeP1Space(mesh);
  auto u = space->CreateFunction<pcms::Real>();
  auto shifted = space->CreateFunction<pcms::Real>();
  const pcms::Real c = 0.5;
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return 1 + x(0) * x(0) - 2 * x(0) * x(1);
                      },
                      u),
                    u);
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return c + 1 + x(0) * x(0) - 2 * x(0) * x(1);
                      },
                      shifted),
                    shifted);
  using pcms::MomentMonomials;
  using pcms::Moments;
  CHECK(pcms::MomentError(u, u) == 0.0);
  // the monomials of X = (x - 1/2) / s and Y, s^2 = 1/6 the mean of
  // |x - (1/2, 1/2)|^2 on the unit square; c against 1, X and Y: P1 reproduces
  // degree 1, the default
  CHECK(pcms::MomentError(u, shifted, Moments{0}) == Approx(c).epsilon(1e-13));
  CHECK(pcms::MomentError(u, shifted) == Approx(c).epsilon(1e-13));
  const auto residuals = pcms::MomentResiduals(u, shifted);
  const auto r = residuals.residuals.GetValues();
  REQUIRE(r.extent(0) == 3);
  REQUIRE(r.extent(1) == 1);
  CHECK(r(0, 0) == Approx(-c).epsilon(1e-13));
  CHECK(std::abs(r(1, 0)) < 1e-13);
  CHECK(residuals.exponents(1, 0) == 1);
  CHECK(residuals.exponents(1, 1) == 0);
  CHECK(residuals.centre[0] == Approx(0.5).epsilon(1e-13));
  CHECK(residuals.centre[1] == Approx(0.5).epsilon(1e-13));
  CHECK(residuals.scale == Approx(1 / std::sqrt(6.0)).epsilon(1e-13));
  // and against X^2 (integral 1/2), X Y (0) and Y^2 (1/2)
  CHECK(pcms::MomentError(u, shifted, Moments{2}, MomentMonomials::Exact) ==
        Approx(c * std::sqrt(1.5)).epsilon(1e-13));
  CHECK_THROWS_AS(pcms::MomentError(u, shifted, Moments{-2}), pcms::pcms_error);

  SECTION("interpolated monomials are those of the target space")
  {
    // c against the P1 interpolants of X^2, X Y and Y^2
    const pcms::Real s = std::sqrt(6.0);
    auto m = space->CreateFunction<pcms::Real>();
    pcms::Real expected = 1;
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                          return s * s * (x(0) - 0.5) * (x(0) - 0.5);
                        },
                        m),
                      m);
    expected += std::pow(pcms::test::Integral(m), 2);
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                          return s * s * (x(0) - 0.5) * (x(1) - 0.5);
                        },
                        m),
                      m);
    expected += std::pow(pcms::test::Integral(m), 2);
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                          return s * s * (x(1) - 0.5) * (x(1) - 0.5);
                        },
                        m),
                      m);
    expected += std::pow(pcms::test::Integral(m), 2);
    const pcms::Real interpolated = pcms::MomentError(u, shifted, Moments{2});
    CHECK(interpolated == Approx(c * std::sqrt(expected)).epsilon(1e-13));
    CHECK(std::abs(interpolated - pcms::MomentError(u, shifted, Moments{2},
                                                    MomentMonomials::Exact)) >
          1e-3);
    CHECK(pcms::MomentResiduals(u, shifted, Moments{3})
            .residuals.GetValues()
            .extent(0) == 10);
  }

  SECTION("a conservative projection preserves the moments of its space")
  {
    // the target mesh coarsens the source mesh
    auto fine_mesh = pcms::test::BuildSquareMesh(lib, 6);
    const auto fine = pcms::test::MakeP1Space(fine_mesh);
    auto source = fine->CreateFunction<pcms::Real>();
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                          return Kokkos::sin(3 * x(0)) * Kokkos::cos(2 * x(1));
                        },
                        source),
                      source);
    auto projected = space->CreateFunction<pcms::Real>();
    pcms::CreateConservativeProjection(fine, space)->Apply(source, projected);
    CHECK(pcms::MomentError(source, projected) < 1e-13);
    CHECK(pcms::MomentError(source, projected, Moments{2}) < 1e-13);
    CHECK(pcms::MomentError(source, projected, Moments{2},
                            MomentMonomials::Exact) > 1e-6);
  }

  SECTION("vector fields: the moments of each component, in one basis")
  {
    const auto vector_space = pcms::CreateLagrangeSpace(
      pcms::omega_h::CreateGeometry(mesh, pcms::detail::DeferredCartesian()), 1,
      2, pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
    const auto vector = pcms::ValueBasis::PhysicalVector();
    auto w = vector_space->CreateFunction<pcms::Real>("w", vector);
    auto w_shifted = vector_space->CreateFunction<pcms::Real>("w", vector);
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                      const pcms::AnalyticValue& v) {
                          v(0) = x(0);
                          v(1) = x(1);
                        },
                        w),
                      w);
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                      const pcms::AnalyticValue& v) {
                          v(0) = x(0) + c;
                          v(1) = x(1) - c;
                        },
                        w_shifted),
                      w_shifted);
    CHECK(pcms::MomentError(w, w_shifted) ==
          Approx(c * std::sqrt(2.0)).epsilon(1e-13));
    // each component differs by c in magnitude, as u and shifted do
    CHECK(pcms::MomentError(w, w_shifted, Moments{2}) ==
          Approx(std::sqrt(2.0) * pcms::MomentError(u, shifted, Moments{2}))
            .epsilon(1e-13));
    CHECK_THROWS_AS(pcms::MomentError(u, w), pcms::pcms_error);
    // two scalars are not a vector
    auto pair = vector_space->CreateFunction<pcms::Real>();
    CHECK_THROWS_AS(pcms::MomentError(pair, w), pcms::pcms_error);
  }

  SECTION("the coordinate systems must match")
  {
    const auto rz = pcms::CreateLagrangeSpace(
      pcms::omega_h::CreateGeometry(mesh, pcms::csys::CreateCylindricalRZ()), 1,
      1, pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
    auto f = rz->CreateFunction<pcms::Real>();
    CHECK_THROWS_AS(pcms::MomentError(u, f), pcms::pcms_error);
  }
}
