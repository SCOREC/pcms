#include "evaluator_test_utils.hpp"
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <Kokkos_Core.hpp>
#include <pcms/field/coordinate_map.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#include <pcms/utility/coordinate_systems/parameter.hpp>
#include "pcms/backends/uniform_grid/uniform_grid_geometry.hpp"
#include <cmath>
#include <numbers>
#include <utility>
#include <vector>

namespace
{

using pcms::Real;
using pcms::test::EvaluateAt;
using pcms::test::SetDofs;
constexpr Real TwoPi = 2 * std::numbers::pi_v<Real>;

std::shared_ptr<const pcms::BoundPoints> Bind(
  const pcms::Geometry& geometry, const std::vector<std::vector<Real>>& points,
  pcms::OutOfBoundsPolicy policy = {})
{
  const auto device = pcms::test::DevicePoints(points);
  return geometry.Bind(
    pcms::CoordinateView<pcms::DeviceMemorySpace>(
      geometry.GetCoordinateSystem(), pcms::MakeConstRank2View(device)),
    policy);
}

} // namespace

TEST_CASE("Periodic geometry: points wrap modulo the period at Bind",
          "[periodic]")
{
  const auto geometry = pcms::test::PeriodicGrid(4, 2.0, 1.0);
  const auto bound = Bind(*geometry, {{1.0}, {1.6}, {0.9}, {7.25}, {-0.4}});
  CHECK(bound->MissingPoints().extent(0) == 0);
  const auto& binding =
    dynamic_cast<const pcms::detail::UniformGridBinding<1>&>(*bound);
  const auto located =
    pcms::test::CopyCoordinatesToHost(bound->LocatedPoints().GetValues());
  const auto cell = Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace{},
                                                        binding.CellIndices());
  const auto xi = Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace{},
                                                      binding.Parametric());
  // [1, 3), h = 0.5
  const int expected_cell[5] = {0, 1, 3, 0, 1};
  const Real expected_xi[5] = {0.0, 0.2, 0.8, 0.5, 0.2};
  const Real expected_phase[5] = {0.0, 0.3, 0.95, 0.125, 0.3};
  for (int i = 0; i < 5; ++i) {
    CHECK(cell(i) == expected_cell[i]);
    CHECK(xi(i, 0) == Catch::Approx(expected_xi[i]).margin(1e-13));
    CHECK(located(i, 0) ==
          Catch::Approx(1.0 + 2.0 * expected_phase[i]).margin(1e-13));
  }
}

TEST_CASE("Periodic geometry: points at a multiple of the period reduce to the "
          "lower end",
          "[periodic]")
{
  for (const auto& [period, x] :
       {std::pair{TwoPi, 33 * TwoPi},
        std::pair{TwoPi, std::nextafter(33 * TwoPi, 0.0)},
        std::pair{0.1, 3.9}}) {
    CAPTURE(period, x);
    const auto bound = Bind(*pcms::test::PeriodicGrid(4, period), {{x}});
    const auto located =
      pcms::test::CopyCoordinatesToHost(bound->LocatedPoints().GetValues());
    CHECK(located(0, 0) >= 0);
    CHECK(located(0, 0) < period);
  }
}

TEST_CASE("Periodic geometry: a grid over any range of the period",
          "[periodic]")
{
  // theta over [-pi, pi), the period 2 pi
  const auto space = pcms::CreateLagrangeSpace(
    pcms::test::PeriodicGrid(4, TwoPi, -TwoPi / 2), 1, 1);
  REQUIRE(space->GetLayout()->GetNumDofHolder() == 4);
  auto u = space->CreateFunction<Real>();
  SetDofs(u, {1, 4, -2, 0.5});
  const Real x = -2.5;
  const auto v =
    EvaluateAt(*space, u, {{x}, {x + TwoPi}, {x - 3 * TwoPi}, {TwoPi / 2}});
  for (int p = 1; p < 3; ++p) {
    CHECK(v[p][0] == Catch::Approx(v[0][0]).margin(1e-12));
  }
  // pi, the upper end, stays: the right edge of the last cell, node 0
  CHECK(v[3][0] == Catch::Approx(1).margin(1e-12));
  const auto bound = Bind(*space->GetGeometry(), {{x + TwoPi}, {TwoPi / 2}});
  const auto located =
    pcms::test::CopyCoordinatesToHost(bound->LocatedPoints().GetValues());
  CHECK(located(0, 0) == Catch::Approx(x).margin(1e-13));
  CHECK(located(1, 0) == TwoPi / 2);
}

TEST_CASE("Periodic Lagrange order 1: nodes, midpoints and slopes",
          "[periodic][lagrange]")
{
  const int n = 6;
  const Real h = 0.5;
  const auto space =
    pcms::CreateLagrangeSpace(pcms::test::PeriodicGrid(n, 3.0, 1.0), 1, 1);
  REQUIRE(space->GetLayout()->GetNumDofHolder() == n);
  auto u = space->CreateFunction<Real>();
  const std::vector<Real> g = {1, 4, -2, 0.5, 3, 7};
  SetDofs(u, g);
  for (int i = 0; i < n; ++i) {
    const Real x = 1.0 + h * i;
    const Real next = g[(i + 1) % n];
    const auto v = EvaluateAt(*space, u, {{x}, {x + 0.5 * h}});
    CHECK(v[0][0] == Catch::Approx(g[i]).margin(1e-13));
    CHECK(v[1][0] == Catch::Approx(0.5 * (g[i] + next)).margin(1e-13));
    const auto d = EvaluateAt(*space, u, {{x + 0.25 * h}},
                              pcms::DifferentialOperator::CovariantDerivative);
    CHECK(d[0][0] == Catch::Approx((next - g[i]) / h).margin(1e-12));
  }
  // the last cell ends at the first node
  const auto wrapped = EvaluateAt(*space, u, {{1.0 + 3.0 - 0.25 * h}});
  CHECK(wrapped[0][0] ==
        Catch::Approx(0.25 * g[5] + 0.75 * g[0]).margin(1e-12));
}

TEST_CASE("Periodic Lagrange order 1: a space that does not identify the "
          "seam interpolates lifted values",
          "[periodic][lagrange]")
{
  // phi = x + 0.2 sin(x) on [0, 2 pi], its end node 2 pi apart from the first
  const auto space = pcms::CreateLagrangeSpace(pcms::test::PeriodicGrid(8), 1,
                                               1, {.identify_seams = false});
  REQUIRE(space->GetLayout()->GetNumDofHolder() == 9);
  std::vector<Real> phi;
  for (int i = 0; i <= 8; ++i) {
    const Real x = TwoPi * i / 8;
    phi.push_back(x + 0.2 * std::sin(x));
  }
  auto u = space->CreateFunction<Real>();
  SetDofs(u, phi);
  const Real h = TwoPi / 8;
  const Real x = TwoPi - 0.25 * h;
  const Real last = 0.25 * phi[7] + 0.75 * phi[8];
  const auto v = EvaluateAt(*space, u, {{x}, {x + TwoPi}, {x - 2 * TwoPi}});
  const auto d = EvaluateAt(*space, u, {{x}, {x + TwoPi}},
                            pcms::DifferentialOperator::CovariantDerivative);
  for (int p = 0; p < 3; ++p) {
    CHECK(v[p][0] == Catch::Approx(last).margin(1e-12));
  }
  for (int p = 0; p < 2; ++p) {
    CHECK(d[p][0] == Catch::Approx((phi[8] - phi[7]) / h).margin(1e-12));
  }
  // the end node itself stays: the upper end is not moved
  CHECK(EvaluateAt(*space, u, {{TwoPi}})[0][0] ==
        Catch::Approx(phi[8]).margin(1e-13));
}

TEST_CASE("Periodic Lagrange order 1: an interpolator reaches target sites "
          "on the end of the period",
          "[periodic][lagrange]")
{
  const auto source =
    pcms::CreateLagrangeSpace(pcms::test::PeriodicGrid(4), 1, 1);
  pcms::UniformGrid<1> grid;
  grid.bot_left = {TwoPi / 2};
  grid.edge_length = {TwoPi / 2};
  grid.divisions = {2};
  const auto target = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(
      grid, source->GetGeometry()->GetCoordinateSystem()),
    1, 1);
  auto u = source->CreateFunction<Real>();
  SetDofs(u, {1, 4, -2, 0.5});
  auto v = target->CreateFunction<Real>();
  pcms::CreateInterpolator<Real>(source, target)->Apply(u, v);
  // x = 2 pi is x = 0
  const auto values = pcms::test::GetDofs(v);
  REQUIRE(values.size() == 3);
  CHECK(values[0] == Catch::Approx(-2).margin(1e-13));
  CHECK(values[2] == Catch::Approx(1).margin(1e-13));
}

TEST_CASE("Periodic Lagrange: <E x, y> = <x, E^T y> and the rows are E",
          "[periodic][adjoint]")
{
  std::vector<std::vector<Real>> points;
  for (int i = 0; i < 31; ++i) {
    points.push_back({-5.0 + 11.0 * (i + 0.37) / 31});
  }
  pcms::test::CheckAdjointAndRows(
    pcms::CreateLagrangeSpace(pcms::test::PeriodicGrid(9, 3.0, -1.0), 1, 1),
    points);
}

TEST_CASE("Periodic Lagrange: the matrix-free projection onto a refined "
          "space conserves the integral",
          "[periodic][projection]")
{
  // the target cells halve the source cells, so the natural quadrature of
  // the target integrates (source) x (target basis) exactly and the
  // projection of a field whose space holds the constants keeps its integral
  const auto source_space =
    pcms::CreateLagrangeSpace(pcms::test::PeriodicGrid(8, 3.0, 1.0), 1, 1);
  const auto target_space =
    pcms::CreateLagrangeSpace(pcms::test::PeriodicGrid(16, 3.0, 1.0), 1, 1);
  auto source = source_space->CreateFunction<Real>();
  SetDofs(source, {1, 4, -2, 0.5, 3, 7, -1, 2});
  const Real expected = pcms::L2Integral(source_space).Apply(source);
  CHECK(expected == Catch::Approx(3.0 / 8 * 14.5).epsilon(1e-14));
  const pcms::L2Integral integral(target_space);
  for (const auto mass :
       {pcms::MassMatrixType::Consistent, pcms::MassMatrixType::Lumped}) {
    CAPTURE(static_cast<int>(mass));
    pcms::ProjectionOptions options;
    options.mass.type = mass;
    options.mass.solve.relative_tolerance = 1e-14;
    auto target = target_space->CreateFunction<Real>();
    pcms::CreateProjection(source_space, target_space, options)
      ->Apply(source, target);
    CHECK(integral.Apply(target) == Catch::Approx(expected).epsilon(1e-13));
  }
}

TEST_CASE("Spline spaces on a periodic grid are over its cover",
          "[periodic][spline]")
{
  const auto space = pcms::CreateSplineSpace(pcms::test::PeriodicGrid(8));
  REQUIRE(space->GetLayout()->GetNumDofHolder() == 9);
  auto u = space->CreateFunction<Real>();
  SetDofs(u, pcms::test::Pseudo(9, 4));
  const auto v = EvaluateAt(*space, u, {{1.3}, {1.3 + TwoPi}, {1.3 - TwoPi}});
  for (int p = 1; p < 3; ++p) {
    CHECK(v[p][0] == Catch::Approx(v[0][0]).margin(1e-12));
  }
}

TEST_CASE("Periodic geometry: a bind through a map reduces the mapped points",
          "[periodic][map]")
{
  // (R, theta, Z) with theta in [0, 2 pi); the map gives theta in (-pi, pi]
  pcms::UniformGrid<3> grid;
  grid.bot_left = {0.5, 0.0, -1.0};
  grid.edge_length = {1.0, TwoPi, 2.0};
  grid.divisions = {2, 16, 2};
  const auto geometry = pcms::uniform_grid::CreateGeometry(
    grid, pcms::csys::CreateCylindricalRThetaZ());
  const auto points = pcms::test::DevicePoints({{0.0, -1.0, 0.0}});
  const auto bound =
    pcms::CreateMappedSpace(pcms::CreateLagrangeSpace(geometry, 1, 1),
                            pcms::CreateCartesianToCylindrical())
      ->GetGeometry()
      ->Bind(pcms::CoordinateView<pcms::DeviceMemorySpace>(
        pcms::csys::CreateCartesian(3), pcms::MakeConstRank2View(points)));
  // the points the grid located
  const auto located =
    pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(
      dynamic_cast<const pcms::detail::UniformGridBinding<3>&>(*bound)
        .LocatedPointValues()));
  CHECK(located(0, 1) == Catch::Approx(1.5 * std::numbers::pi).margin(1e-13));
}

TEST_CASE("Periodic geometry: a mapped space seen from a periodic system "
          "takes points beyond the period",
          "[periodic][map]")
{
  // a Cartesian grid seen from (R, theta, Z): only the grid locates points
  pcms::UniformGrid<3> grid;
  grid.bot_left = {-2.0, -2.0, -1.0};
  grid.edge_length = {4.0, 4.0, 2.0};
  grid.divisions = {4, 4, 2};
  const auto space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(grid, pcms::csys::CreateCartesian(3)), 1,
    3);
  const auto mapped =
    pcms::CreateMappedSpace(space, pcms::CreateCylindricalToCartesian());
  auto position = space->CreateFunction<Real>(
    "x",
    pcms::ValueBasis{pcms::csys::CreateCartesian(3),
                     pcms::ComponentScaling::Physical, pcms::values::Vector});
  const auto holders = pcms::test::CopyCoordinatesToHost(
    space->GetLayout()->GetDOFHolderCoordinates().GetValues());
  std::vector<Real> dofs;
  for (std::size_t i = 0; i < holders.extent(0); ++i) {
    for (std::size_t d = 0; d < 3; ++d) {
      dofs.push_back(holders(i, d));
    }
  }
  SetDofs(position, dofs);
  const std::vector<std::vector<Real>> rtz = {
    {1.0, TwoPi + 0.3, 0.2}, {0.7, -4.0, -0.5}, {1.5, 3 * TwoPi, 0.0}};
  const auto points = pcms::test::DevicePoints(rtz);
  const auto bound =
    mapped->GetGeometry()->Bind(pcms::CoordinateView<pcms::DeviceMemorySpace>(
      pcms::csys::CreateCylindricalRThetaZ(),
      pcms::MakeConstRank2View(points)));
  REQUIRE(bound->MissingPoints().extent(0) == 0);
  // the position in physical cylindrical components: (R, 0, Z)
  const pcms::ValueBasis cylindrical{pcms::csys::CreateCylindricalRThetaZ(),
                                     pcms::ComponentScaling::Physical,
                                     pcms::values::Vector};
  Kokkos::View<Real**, pcms::DeviceMemorySpace> out("out", rtz.size(), 3);
  mapped->CreatePointEvaluator<Real>(bound)->Evaluate(
    position, pcms::ValueView<Real, pcms::DeviceMemorySpace>(
                cylindrical, pcms::MakeRank2View(out)));
  const auto host =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace{}, out);
  for (std::size_t i = 0; i < rtz.size(); ++i) {
    CAPTURE(i);
    CHECK(host(i, 0) == Catch::Approx(rtz[i][0]).margin(1e-12));
    CHECK(host(i, 1) == Catch::Approx(0.0).margin(1e-12));
    CHECK(host(i, 2) == Catch::Approx(rtz[i][2]).margin(1e-12));
  }
}

TEST_CASE("Periodic geometry: a toroidal wedge interpolates onto the full "
          "torus as its periodic extension",
          "[periodic]")
{
  const Real wedge = TwoPi / 15;
  const auto system = pcms::csys::CreateCylindricalRThetaZ(wedge);
  pcms::UniformGrid<3> cells;
  cells.bot_left = {1.0, 0.0, 0.0};
  cells.edge_length = {1.0, wedge, 1.0};
  cells.divisions = {2, 4, 1};
  const auto source = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(cells, system), 1, 3);
  auto u = source->CreateFunction<Real>(
    "u", pcms::ValueBasis{system, pcms::ComponentScaling::Physical,
                          pcms::values::Vector});
  SetDofs(u, pcms::test::Pseudo(3 * static_cast<std::size_t>(
                                      source->GetLayout()->GetNumDofHolder()),
                                7));
  const auto onto = [&](Real period) {
    const auto torus = pcms::csys::CreateCylindricalRThetaZ(period);
    cells.edge_length = {1.0, period, 1.0};
    cells.divisions = {2, 45, 1};
    return pcms::CreateLagrangeSpace(
      pcms::uniform_grid::CreateGeometry(cells, torus), 1, 3);
  };
  const auto target = onto(TwoPi);
  auto v = target->CreateFunction<Real>(
    "v",
    pcms::ValueBasis{target->GetGeometry()->GetCoordinateSystem(),
                     pcms::ComponentScaling::Physical, pcms::values::Vector});
  pcms::CreateInterpolator<Real>(source, target)->Apply(u, v);
  const auto holders = pcms::test::CopyCoordinatesToHost(
    target->GetLayout()->GetDOFHolderCoordinates().GetValues());
  std::vector<std::vector<Real>> reduced;
  for (std::size_t i = 0; i < holders.extent(0); ++i) {
    reduced.push_back(
      {holders(i, 0), std::fmod(holders(i, 1), wedge), holders(i, 2)});
  }
  const auto expected = EvaluateAt(*source, u, reduced);
  const auto values = pcms::test::GetDofs(v);
  REQUIRE(values.size() == 3 * reduced.size());
  for (std::size_t i = 0; i < values.size(); ++i) {
    CAPTURE(i);
    CHECK(values[i] == Catch::Approx(expected[i / 3][i % 3]).margin(1e-12));
  }
  // 2 pi / 7 is not a multiple of 2 pi / 15
  CHECK_THROWS_WITH(pcms::CreateInterpolator<Real>(source, onto(TwoPi / 7)),
                    Catch::Matchers::ContainsSubstring(
                      "'cylindrical_rthetaz', period 0.897597901 along axis "
                      "1 is not the geometry's coordinate system "
                      "'cylindrical_rthetaz', period 0.4188790205 along axis "
                      "1"));
}

TEST_CASE("Periodic geometry: a point at the upper end of a periodic axis "
          "stays",
          "[periodic]")
{
  const bool identify_seams = GENERATE(true, false);
  CAPTURE(identify_seams);
  const auto space = pcms::CreateLagrangeSpace(
    pcms::test::PeriodicGrid(8), 1, 1, {.identify_seams = identify_seams});
  auto u = space->CreateFunction<Real>();
  SetDofs(
    u, pcms::test::Pseudo(
         static_cast<std::size_t>(space->GetLayout()->GetNumDofHolder()), 6));
  const auto bound = Bind(*space->GetGeometry(), {{TwoPi}});
  CHECK(pcms::test::CopyCoordinatesToHost(bound->LocatedPoints().GetValues())(
          0, 0) == TwoPi);
  // the limit from inside the last cell; identified, the value of node 0
  const auto at_end = EvaluateAt(*space, u, {{TwoPi}, {TwoPi - 1e-9}, {0.0}});
  CHECK(at_end[0][0] == Catch::Approx(at_end[1][0]).margin(1e-7));
  if (identify_seams) {
    CHECK(at_end[0][0] == Catch::Approx(at_end[2][0]).margin(1e-12));
  }
  CHECK(EvaluateAt(*space, u, {{TwoPi}},
                   pcms::DifferentialOperator::CovariantDerivative)
          .size() == 1);
}

TEST_CASE("Periodic axes in the shape of a BOUT++ toroidal-plane grid: a "
          "scalar on the identified space, the position on the cover",
          "[periodic]")
{
  // index coordinates (x, y, z), y periodic over ny and z over nz; the
  // position is (R(x, y), z dz, Z(x, y)), periodic in y
  constexpr int nx = 4;
  constexpr int ny = 6;
  constexpr int nz = 8;
  constexpr Real dz = TwoPi / (5 * nz);
  const auto r = [](Real x, Real y) {
    return 2 + 0.1 * x + 0.2 * std::cos(TwoPi * y / ny);
  };
  const auto z_of = [](Real x, Real y) {
    return 0.5 * x + 0.3 * std::sin(TwoPi * y / ny);
  };
  const auto index =
    pcms::csys::CreateParameterSystem("index", 3, {{1, ny}, {2, nz}});
  pcms::UniformGrid<3> cells;
  cells.bot_left = {0.0, 0.0, 0.0};
  cells.edge_length = {nx, ny, nz};
  cells.divisions = {nx, ny, nz};
  const auto geometry = pcms::uniform_grid::CreateGeometry(cells, index);
  const auto pressure_space = pcms::CreateLagrangeSpace(geometry, 1, 1);
  // the option is per space: the position is on the cover along y and z
  const auto position_space =
    pcms::CreateLagrangeSpace(geometry, 1, 3, {.identify_seams = false});
  REQUIRE(pressure_space->GetLayout()->GetNumDofHolder() == (nx + 1) * ny * nz);
  REQUIRE(position_space->GetLayout()->GetNumDofHolder() ==
          (nx + 1) * (ny + 1) * (nz + 1));

  const Real period = dz * nz;
  auto position = position_space->CreateFunction<Real>(
    "position", pcms::ValueBasis::Coordinates(
                  pcms::csys::CreateCylindricalRThetaZ(period)));
  const auto holders = pcms::test::CopyCoordinatesToHost(
    position_space->GetLayout()->GetDOFHolderCoordinates().GetValues());
  std::vector<Real> values;
  for (std::size_t i = 0; i < holders.extent(0); ++i) {
    const Real x = holders(i, 0);
    const Real y = holders(i, 1);
    values.insert(values.end(), {r(x, y), holders(i, 2) * dz, z_of(x, y)});
  }
  SetDofs(position, values);
  auto pressure = pressure_space->CreateFunction<Real>();
  SetDofs(pressure,
          pcms::test::Pseudo(static_cast<std::size_t>(
                               pressure_space->GetLayout()->GetNumDofHolder()),
                             5));

  // nodes, among them on both end planes, which are not moved
  const auto nodes =
    EvaluateAt(*position_space, position, {{2, 3, 5}, {1, ny, 2}, {3, 2, nz}});
  const std::vector<Real> expected = {r(2, 3), 5 * dz, z_of(2, 3)};
  for (int c = 0; c < 3; ++c) {
    CHECK(nodes[0][c] == Catch::Approx(expected[c]).margin(1e-12));
  }
  CHECK(nodes[1][0] == Catch::Approx(r(1, 0)).margin(1e-12));
  CHECK(nodes[2][1] == Catch::Approx(nz * dz).margin(1e-12));
  // past the y seam, the z seam and both
  const std::vector<std::vector<Real>> past = {
    {1.5, ny + 0.25, 3.0}, {1.5, 2.5, nz + 0.25}, {2.5, ny + 1.5, nz + 3.5}};
  const std::vector<std::vector<Real>> reduced = {
    {1.5, 0.25, 3.0}, {1.5, 2.5, 0.25}, {2.5, 1.5, 3.5}};
  const auto at_past = EvaluateAt(*position_space, position, past);
  const auto at_reduced = EvaluateAt(*position_space, position, reduced);
  const auto p_past = EvaluateAt(*pressure_space, pressure, past);
  const auto p_reduced = EvaluateAt(*pressure_space, pressure, reduced);
  for (std::size_t p = 0; p < past.size(); ++p) {
    CAPTURE(p);
    for (int c = 0; c < 3; ++c) {
      CHECK(at_past[p][c] == Catch::Approx(at_reduced[p][c]).margin(1e-12));
    }
    CHECK(at_past[p][1] == Catch::Approx(reduced[p][2] * dz).margin(1e-12));
    CHECK(p_past[p][0] == Catch::Approx(p_reduced[p][0]).margin(1e-12));
  }
  // continuous through y = ny and z = nz on the cover, phi modulo the period
  const Real eps = 1e-6;
  const auto seam = EvaluateAt(*position_space, position,
                               {{1.5, ny - eps, 3.0},
                                {1.5, eps, 3.0},
                                {1.5, 2.5, nz - eps},
                                {1.5, 2.5, eps}});
  for (int c = 0; c < 3; ++c) {
    CHECK(seam[0][c] == Catch::Approx(seam[1][c]).margin(1e-5));
  }
  CHECK(seam[2][0] == Catch::Approx(seam[3][0]).margin(1e-12));
  CHECK(std::remainder(seam[2][1] - seam[3][1], period) ==
        Catch::Approx(0.0).margin(1e-5));
  CHECK(seam[2][1] == Catch::Approx(nz * dz).margin(1e-5));
  // index points outside x stay outside
  CHECK(Bind(*geometry, {{nx + 0.5, 1.0, 1.0}},
             pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL})
          ->MissingPoints()
          .extent(0) == 1);
}

TEST_CASE("Periodic geometry: a grid longer than the period is refused",
          "[periodic]")
{
  const auto system =
    pcms::csys::CreateParameterSystem("periodic_t", 1, {{0, TwoPi}});
  pcms::UniformGrid<1> grid;
  grid.bot_left = {0};
  grid.edge_length = {2 * TwoPi};
  grid.divisions = {8};
  CHECK_THROWS_WITH(
    pcms::uniform_grid::CreateGeometry(grid, system),
    Catch::Matchers::ContainsSubstring("longer than its period"));
  grid.edge_length = {TwoPi};
  CHECK_NOTHROW(pcms::uniform_grid::CreateGeometry(grid, system));
}

TEST_CASE("The polynomial degree uniform-grid spaces reproduce",
          "[periodic][degree]")
{
  const auto system = pcms::csys::CreateParameterSystem("index", 2, {{1, 4.0}});
  pcms::UniformGrid<2> cells;
  cells.bot_left = {0.0, 0.0};
  cells.edge_length = {2.0, 4.0};
  cells.divisions = {2, 4};
  const auto grid = pcms::uniform_grid::CreateGeometry(cells, system);
  CHECK(pcms::CreateLagrangeSpace(grid, 0, 1)->ReproducedPolynomialDegree() ==
        0);
  // the identified seam breaks the polynomials across it; the cover does not
  CHECK(pcms::CreateLagrangeSpace(grid, 1, 1)->ReproducedPolynomialDegree() ==
        -1);
  CHECK(pcms::CreateLagrangeSpace(grid, 1, 1, {.identify_seams = false})
          ->ReproducedPolynomialDegree() == 1);
  cells.edge_length = {2.0, 3.0};
  cells.divisions = {2, 3};
  const auto open = pcms::uniform_grid::CreateGeometry(cells, system);
  CHECK(pcms::CreateLagrangeSpace(open, 1, 1)->ReproducedPolynomialDegree() ==
        1);
  CHECK(pcms::CreateSplineSpace(open)->ReproducedPolynomialDegree() == -1);
}
