#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <Kokkos_Core.hpp>
#include <pcms/utility/coordinate_system.hpp>
#include <pcms/field/coordinate_map.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/utility/coordinate_view.hpp>
#include <pcms/field/detail/value_transform.hpp>
#include <pcms/field/value_view.hpp>
#include <cmath>
#include <random>
#include <vector>
#include "pcms/utility/coordinate_systems/cartesian.hpp"
#include "pcms/utility/coordinate_systems/cylindrical.hpp"
#include "pcms/utility/coordinate_systems/parameter.hpp"
#include "field_test_utils.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using pcms::ComponentScaling;
using pcms::CoordinateView;
using pcms::DeviceMemorySpace;
using pcms::FieldValueType;
using pcms::HostMemorySpace;
using pcms::Real;
using pcms::ValueBasis;
using pcms::ValueView;
using pcms::Variance;
using pcms::detail::SameCoordinateSystem;

namespace
{

ValueBasis CylindricalVector()
{
  return ValueBasis{pcms::csys::CreateCylindricalRThetaZ(),
                    ComponentScaling::Physical, pcms::values::Vector};
}

ValueBasis CartesianVector()
{
  return ValueBasis{pcms::csys::CreateCartesian(3), ComponentScaling::Physical,
                    pcms::values::Vector};
}

ValueBasis NaturalCylindricalVector()
{
  return ValueBasis{pcms::csys::CreateCylindricalRThetaZ(),
                    ComponentScaling::Natural, pcms::values::Vector};
}

// The query points `data` bound through `map` on a grid of the map's target
// system, [-10, 10] along every axis but its periodic axes, which it spans
// once from -length / 2.
std::shared_ptr<const pcms::BoundPoints> BindThrough(
  const std::shared_ptr<const pcms::CoordinateMap>& map,
  const Kokkos::View<Real**, DeviceMemorySpace>& data,
  pcms::OutOfBoundsPolicy policy = {})
{
  pcms::UniformGrid<3> grid;
  grid.bot_left = {-10.0, -10.0, -10.0};
  grid.edge_length = {20.0, 20.0, 20.0};
  grid.divisions = {1, 1, 1};
  for (const auto& id : map->GetTargetCoordinateSystem()->PeriodicAxes()) {
    grid.bot_left[id.axis] = -id.length / 2;
    grid.edge_length[id.axis] = id.length;
  }
  return pcms::CreateMappedSpace(
           pcms::CreateLagrangeSpace(pcms::uniform_grid::CreateGeometry(
                                       grid, map->GetTargetCoordinateSystem()),
                                     1, 1),
           map)
    ->GetGeometry()
    ->Bind(pcms::test::MakeCoords(data, map->GetSourceCoordinateSystem()),
           policy);
}

// Re-expresses `values` in place from `in` to `out` at the bound points.
void ConvertInPlace(const pcms::BoundPoints& bound, const ValueBasis& in,
                    const ValueBasis& out,
                    Kokkos::View<Real**, DeviceMemorySpace> values)
{
  pcms::detail::ConvertValues(
    bound,
    ValueView<const Real, DeviceMemorySpace>(in,
                                             pcms::MakeConstRank2View(values)),
    ValueView<Real, DeviceMemorySpace>(out, pcms::MakeRank2View(values)));
}

} // namespace

TEST_CASE("coordinate systems: structural equality")
{
  // Independently constructed systems of the same family and dimension are
  // the same system: equality is structural, never pointer identity.
  REQUIRE(pcms::detail::SameCoordinateSystem(pcms::csys::CreateCartesian(3),
                                             pcms::csys::CreateCartesian(3)));
  REQUIRE(pcms::csys::CreateCartesian(3) != pcms::csys::CreateCartesian(3));
  REQUIRE(
    pcms::detail::SameCoordinateSystem(pcms::csys::CreateCylindricalRThetaZ(),
                                       pcms::csys::CreateCylindricalRThetaZ()));
  // Distinct dimensions and families are distinct systems.
  REQUIRE_FALSE(pcms::detail::SameCoordinateSystem(
    pcms::csys::CreateCartesian(2), pcms::csys::CreateCartesian(3)));
  REQUIRE_FALSE(pcms::detail::SameCoordinateSystem(
    pcms::csys::CreateCylindricalRZ(), pcms::csys::CreateCylindricalRThetaZ()));
  REQUIRE(pcms::csys::CreateCartesian(2)->Dimension() == 2);
  REQUIRE(pcms::csys::CreateCylindricalRZ()->Dimension() == 2);
  REQUIRE(pcms::csys::CreateCylindricalRThetaZ()->Dimension() == 3);

  // Cartesian and cylindrical RZ have the identity metric, RThetaZ does not
  REQUIRE(pcms::csys::CreateCartesian(3)->IsOrthonormal());
  REQUIRE(pcms::csys::CreateCylindricalRZ()->IsOrthonormal());
  REQUIRE_FALSE(pcms::csys::CreateCylindricalRThetaZ()->IsOrthonormal());
}

TEST_CASE("coordinate systems: ResolveCoordinateSystem resolves the deferred "
          "Cartesian placeholder from the data dimension")
{
  const auto placeholder = pcms::detail::DeferredCartesian();
  REQUIRE(pcms::detail::SameCoordinateSystem(
    pcms::detail::ResolveCoordinateSystem(placeholder, 2),
    pcms::csys::CreateCartesian(2)));
  REQUIRE(pcms::detail::SameCoordinateSystem(
    pcms::detail::ResolveCoordinateSystem(placeholder, 3),
    pcms::csys::CreateCartesian(3)));
  // A concrete coordinate system validates against the data dimension instead.
  const auto concrete = pcms::csys::CreateCylindricalRThetaZ();
  REQUIRE(pcms::detail::SameCoordinateSystem(
    pcms::detail::ResolveCoordinateSystem(concrete, 3),
    pcms::csys::CreateCylindricalRThetaZ()));
  REQUIRE_THROWS_WITH(pcms::detail::ResolveCoordinateSystem(concrete, 2),
                      ContainsSubstring("coordinate columns"));
  REQUIRE_THROWS_WITH(pcms::detail::ResolveCoordinateSystem(nullptr, 2),
                      ContainsSubstring("null"));
  // A Cartesian that already states its dimension is validated like any
  // other system, not silently rewritten to the data's dimension.
  REQUIRE_THROWS_WITH(
    pcms::detail::ResolveCoordinateSystem(pcms::csys::CreateCartesian(3), 2),
    ContainsSubstring("coordinate columns"));
  // The unresolved placeholder's Kind self-explains in error messages.
  REQUIRE(placeholder->Kind() == "cartesian (dimension deferred)");
  // Deferred() is the only route to a dimension-0 Cartesian.
  REQUIRE_THROWS_WITH(pcms::csys::CreateCartesian(0),
                      ContainsSubstring("1..3"));
  REQUIRE_THROWS_WITH(pcms::csys::CreateCartesian(4),
                      ContainsSubstring("1..3"));
}

TEST_CASE("CoordinateView validates the dimension; family form derives it")
{
  auto pts2 = pcms::test::CreateDeviceCoordinateView(
    {0.0, 1.0, 2.0, 3.0}, pcms::detail::DeferredCartesian(), 2);
  // Family form: dimension from extent(1).
  CoordinateView<DeviceMemorySpace> v(pcms::detail::DeferredCartesian(),
                                      pcms::MakeConstRank2View(pts2.view));
  REQUIRE(pcms::detail::SameCoordinateSystem(v.GetCoordinateSystem(),
                                             pcms::csys::CreateCartesian(2)));
  // Mis-declared buffer fails at its entry point.
  REQUIRE_THROWS_WITH(
    CoordinateView<DeviceMemorySpace>(pcms::csys::CreateCylindricalRThetaZ(),
                                      pcms::MakeConstRank2View(pts2.view)),
    ContainsSubstring("coordinate columns"));
}

TEST_CASE("CartesianToCylindrical: Bind produces known values")
{
  const std::vector<Real> xyz = {1.0,  0.0, 0.5,  //
                                 0.0,  2.0, -1.0, //
                                 -3.0, 0.0, 2.0,  //
                                 1.0,  1.0, 0.0};
  auto data = pcms::test::CreateDeviceRank2View(xyz, 3);
  const auto map = pcms::CreateCartesianToCylindrical();
  REQUIRE(pcms::detail::SameCoordinateSystem(map->GetSourceCoordinateSystem(),
                                             pcms::csys::CreateCartesian(3)));
  REQUIRE(pcms::detail::SameCoordinateSystem(
    map->GetTargetCoordinateSystem(), pcms::csys::CreateCylindricalRThetaZ()));

  const auto bound =
    map->Bind(pcms::test::MakeCoords(data, pcms::csys::CreateCartesian(3)));
  REQUIRE(pcms::detail::SameCoordinateSystem(
    bound->MappedPoints().GetCoordinateSystem(),
    pcms::csys::CreateCylindricalRThetaZ()));
  REQUIRE(bound->NumPoints() == 4);

  auto out =
    pcms::test::CopyCoordinatesToHost(bound->MappedPoints().GetValues());
  for (size_t i = 0; i < 4; ++i) {
    const Real x = xyz[3 * i], y = xyz[3 * i + 1], z = xyz[3 * i + 2];
    CAPTURE(i);
    REQUIRE_THAT(out(i, 0),
                 WithinAbs(std::sqrt(x * x + y * y), pcms::test::ExactTol));
    REQUIRE_THAT(out(i, 1), WithinAbs(std::atan2(y, x), pcms::test::ExactTol));
    REQUIRE_THAT(out(i, 2), WithinAbs(z, pcms::test::ExactTol));
  }

  // Values run opposite to points: a cylindrical field becomes Cartesian.
  REQUIRE(pcms::detail::PlanConversion(CylindricalVector(), CartesianVector(),
                                       *map->GetTargetCoordinateSystem(),
                                       map->GetSourceCoordinateSystem().get())
            .pull_back);
}

TEST_CASE("round trip via sequential Bind calls")
{
  const std::vector<Real> xyz = {0.3, -0.4, 1.0, 2.0, 1.0, -0.5, 0.0, 0.0, 3.0};
  auto data = pcms::test::CreateDeviceRank2View(xyz, 3);
  const auto stage1 = pcms::CreateCartesianToCylindrical()->Bind(
    pcms::test::MakeCoords(data, pcms::csys::CreateCartesian(3)));
  const auto stage2 =
    pcms::CreateCylindricalToCartesian()->Bind(stage1->MappedPoints());
  auto out =
    pcms::test::CopyCoordinatesToHost(stage2->MappedPoints().GetValues());
  for (size_t i = 0; i < xyz.size() / 3; ++i) {
    for (int d = 0; d < 3; ++d) {
      REQUIRE_THAT(out(i, d), WithinAbs(xyz[3 * i + d], pcms::test::ExactTol));
    }
  }
}

TEST_CASE("Bind returns owned output and completes before returning")
{
  const std::vector<Real> xyz = {1.0, 0.0, 3.0};
  auto data = pcms::test::CreateDeviceRank2View(xyz, 3);
  const auto bound = pcms::CreateCartesianToCylindrical()->Bind(
    pcms::test::MakeCoords(data, pcms::csys::CreateCartesian(3)));
  // Clobber the caller's buffer after Bind; the owned output stands.
  Kokkos::deep_copy(data, -99.0);
  auto out =
    pcms::test::CopyCoordinatesToHost(bound->MappedPoints().GetValues());
  REQUIRE_THAT(out(0, 0), WithinAbs(1.0, pcms::test::ExactTol));
  REQUIRE_THAT(out(0, 1), WithinAbs(0.0, pcms::test::ExactTol));
  REQUIRE_THAT(out(0, 2), WithinAbs(3.0, pcms::test::ExactTol));
}

TEST_CASE("one map instance serves multiple point sets")
{
  const auto map = pcms::CreateCartesianToCylindrical();
  auto a = pcms::test::CreateDeviceRank2View({1.0, 0.0, 0.0}, 3);
  auto b =
    pcms::test::CreateDeviceRank2View({0.0, 2.0, 1.0, -3.0, 0.0, 2.0}, 3);
  const auto bound_a =
    map->Bind(pcms::test::MakeCoords(a, pcms::csys::CreateCartesian(3)));
  const auto bound_b =
    map->Bind(pcms::test::MakeCoords(b, pcms::csys::CreateCartesian(3)));
  REQUIRE(bound_a->NumPoints() == 1);
  REQUIRE(bound_b->NumPoints() == 2);
  auto out_a =
    pcms::test::CopyCoordinatesToHost(bound_a->MappedPoints().GetValues());
  auto out_b =
    pcms::test::CopyCoordinatesToHost(bound_b->MappedPoints().GetValues());
  REQUIRE_THAT(out_a(0, 1), WithinAbs(0.0, pcms::test::ExactTol));
  REQUIRE_THAT(out_b(0, 1), WithinAbs(M_PI / 2.0, pcms::test::ExactTol));
  REQUIRE_THAT(out_b(1, 1), WithinAbs(M_PI, pcms::test::ExactTol));
}

TEST_CASE("Bind rejects a source system that is not the map's own")
{
  const std::vector<Real> pts = {1.0, 0.0, 0.0};
  auto data = pcms::test::CreateDeviceRank2View(pts, 3);
  REQUIRE_THROWS_WITH(
    pcms::CreateCartesianToCylindrical()->Bind(
      pcms::test::MakeCoords(data, pcms::csys::CreateCylindricalRThetaZ())),
    ContainsSubstring("source coordinate system"));
}

TEST_CASE("bound map: manufactured pushforward rotates vector components")
{
  // Radial unit vectors in cylindrical components must become
  // (cos theta, sin theta, 0) in Cartesian components.
  const std::vector<Real> rtz = {1.0, 0.0,        0.0, //
                                 2.0, M_PI / 2.0, 1.0, //
                                 0.5, M_PI / 4.0, -1.0};
  std::vector<Real> xyz(rtz.size());
  for (size_t i = 0; i < 3; ++i) {
    xyz[3 * i] = rtz[3 * i] * std::cos(rtz[3 * i + 1]);
    xyz[3 * i + 1] = rtz[3 * i] * std::sin(rtz[3 * i + 1]);
    xyz[3 * i + 2] = rtz[3 * i + 2];
  }
  auto data = pcms::test::CreateDeviceRank2View(xyz, 3);
  const auto bound = BindThrough(pcms::CreateCartesianToCylindrical(), data);
  REQUIRE(bound->NumPoints() == 3);

  auto values = pcms::test::CreateDeviceRank2View(
    {1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0}, 3);
  ConvertInPlace(*bound, CylindricalVector(), CartesianVector(), values);
  auto out =
    pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(values));
  for (size_t i = 0; i < 3; ++i) {
    const Real theta = rtz[3 * i + 1];
    CAPTURE(i);
    REQUIRE_THAT(out(i, 0), WithinAbs(std::cos(theta), pcms::test::ExactTol));
    REQUIRE_THAT(out(i, 1), WithinAbs(std::sin(theta), pcms::test::ExactTol));
    REQUIRE_THAT(out(i, 2), WithinAbs(0.0, pcms::test::ExactTol));
  }
}

TEST_CASE("bound map: points on the axis rotate by the angle they map to")
{
  auto data = pcms::test::CreateDeviceRank2View({0.0, 0.0, 2.0}, 3);
  const auto bound = BindThrough(pcms::CreateCartesianToCylindrical(), data);
  auto mapped = pcms::test::CopyCoordinatesToHost(
    pcms::CreateCartesianToCylindrical()
      ->Bind(pcms::test::MakeCoords(data, pcms::csys::CreateCartesian(3)))
      ->MappedPoints()
      .GetValues());
  REQUIRE_THAT(mapped(0, 0), WithinAbs(0.0, pcms::test::ExactTol));
  const Real theta = mapped(0, 1);

  const std::vector<Real> c = {0.3, -1.2, 0.7};
  auto values = pcms::test::CreateDeviceRank2View(
    {c[0] * std::cos(theta) + c[1] * std::sin(theta),
     -c[0] * std::sin(theta) + c[1] * std::cos(theta), c[2]},
    3);
  ConvertInPlace(*bound, CylindricalVector(), CartesianVector(), values);
  auto out =
    pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(values));
  for (size_t d = 0; d < 3; ++d) {
    REQUIRE_THAT(out(0, d), WithinAbs(c[d], pcms::test::ExactTol));
  }
}

TEST_CASE("bound map: the two cylindrical maps invert each other")
{
  const Real theta = 0.7;
  const std::vector<Real> cart = {2.0 * std::cos(theta), 2.0 * std::sin(theta),
                                  0.3};
  const std::vector<Real> cyl = {2.0, theta, 0.3};
  auto cart_data = pcms::test::CreateDeviceRank2View(cart, 3);
  auto cyl_data = pcms::test::CreateDeviceRank2View(cyl, 3);
  const auto to_cart =
    BindThrough(pcms::CreateCartesianToCylindrical(), cart_data);
  const auto to_cyl =
    BindThrough(pcms::CreateCylindricalToCartesian(), cyl_data);

  // the physical theta-direction unit vector, and covector
  const std::vector<Real> v = {0.0, 1.0, 0.0};
  for (const auto variance : {pcms::values::Vector, pcms::values::Covector}) {
    const ValueBasis physical{pcms::csys::CreateCylindricalRThetaZ(),
                              ComponentScaling::Physical, variance};
    auto values = pcms::test::CreateDeviceRank2View(v, 3);
    const ValueBasis as_cart{pcms::csys::CreateCartesian(3),
                             ComponentScaling::Physical, variance};
    ConvertInPlace(*to_cart, physical, as_cart, values);
    auto a =
      pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(values));
    REQUIRE_THAT(a(0, 0), WithinAbs(-std::sin(theta), pcms::test::ExactTol));
    REQUIRE_THAT(a(0, 1), WithinAbs(std::cos(theta), pcms::test::ExactTol));

    ConvertInPlace(*to_cyl, as_cart, physical, values);
    auto b =
      pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(values));
    for (int d = 0; d < 3; ++d) {
      REQUIRE_THAT(b(0, d), WithinAbs(v[d], pcms::test::ExactTol));
    }
  }
}

TEST_CASE("bound map: the conversion validates the values it is given")
{
  const std::vector<Real> xyz = {1.0, 0.5, 0.0};
  auto data = pcms::test::CreateDeviceRank2View(xyz, 3);
  const auto bound = BindThrough(pcms::CreateCartesianToCylindrical(), data);

  SECTION("natural components are re-expressed too")
  {
    // d/dtheta = R (-sin, cos, 0)
    auto values = pcms::test::CreateDeviceRank2View({0.0, 1.0, 0.0}, 3);
    ConvertInPlace(*bound, NaturalCylindricalVector(), CartesianVector(),
                   values);
    auto out =
      pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(values));
    REQUIRE_THAT(out(0, 0), WithinAbs(-0.5, pcms::test::ExactTol));
    REQUIRE_THAT(out(0, 1), WithinAbs(1.0, pcms::test::ExactTol));
    REQUIRE_THAT(out(0, 2), WithinAbs(0.0, pcms::test::ExactTol));
  }
  SECTION("a basis of another system passes through")
  {
    const ValueBasis rz{pcms::csys::CreateCylindricalRZ(),
                        ComponentScaling::Physical, pcms::values::Vector};
    REQUIRE(pcms::detail::PlanConversion(*bound, rz, rz).front().Identity());
  }
  SECTION("values already in the output basis pass through unchanged")
  {
    auto values = pcms::test::CreateDeviceRank2View({0.3, -0.4, 0.5}, 3);
    ConvertInPlace(*bound, CartesianVector(), CartesianVector(), values);
    auto out =
      pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(values));
    REQUIRE(out(0, 0) == 0.3);
    REQUIRE(out(0, 1) == -0.4);
    REQUIRE(out(0, 2) == 0.5);
  }
  SECTION("a value count that is not the bound point count")
  {
    auto values =
      pcms::test::CreateDeviceRank2View({1.0, 0.0, 0.0, 0.0, 1.0, 0.0}, 3);
    REQUIRE_THROWS_WITH(
      ConvertInPlace(*bound, CylindricalVector(), CartesianVector(), values),
      ContainsSubstring("one row per point"));
  }
}

TEST_CASE("bound map: physical covectors rotate like physical vectors")
{
  const Real theta = 0.7;
  auto data = pcms::test::CreateDeviceRank2View(
    {2.0 * std::cos(theta), 2.0 * std::sin(theta), 0.3}, 3);
  const auto bound = BindThrough(pcms::CreateCartesianToCylindrical(), data);
  auto values = pcms::test::CreateDeviceRank2View({0.0, 1.0, 0.0}, 3);
  const ValueBasis covector{pcms::csys::CreateCylindricalRThetaZ(),
                            ComponentScaling::Physical, pcms::values::Covector};
  ConvertInPlace(*bound, covector,
                 ValueBasis{pcms::csys::CreateCartesian(3),
                            ComponentScaling::Physical, pcms::values::Covector},
                 values);
  auto host =
    pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(values));
  REQUIRE_THAT(host(0, 0), WithinAbs(-std::sin(theta), pcms::test::ExactTol));
  REQUIRE_THAT(host(0, 1), WithinAbs(std::cos(theta), pcms::test::ExactTol));
  REQUIRE_THAT(host(0, 2), WithinAbs(0.0, pcms::test::ExactTol));
}

TEST_CASE("the plane insertion passes covectors and refuses vectors")
{
  auto data = pcms::test::CreateDeviceRank2View({2.0, 0.5, 3.0, -1.0}, 2);
  const auto bound =
    BindThrough(pcms::CreateCoordinateEmbedding(
                  pcms::csys::CreateCylindricalRZ(),
                  pcms::csys::CreateCylindricalRThetaZ(), 1, 0.3),
                data);
  const ValueBasis covector{pcms::csys::CreateCylindricalRThetaZ(),
                            ComponentScaling::Natural, pcms::values::Covector};
  const ValueBasis out{pcms::csys::CreateCylindricalRZ(),
                       ComponentScaling::Physical, pcms::values::Covector};
  // (dR, dtheta, dZ) components of a covector, two points
  auto in =
    pcms::test::CreateDeviceRank2View({1.0, 5.0, 2.0, 3.0, 7.0, 4.0}, 3);
  Kokkos::View<Real**, DeviceMemorySpace> result("result", 2, 2);
  pcms::detail::ConvertValues(
    *bound,
    ValueView<const Real, DeviceMemorySpace>(covector,
                                             pcms::MakeConstRank2View(in)),
    ValueView<Real, DeviceMemorySpace>(out, pcms::MakeRank2View(result)));
  auto host =
    pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(result));
  REQUIRE(host(0, 0) == 1.0);
  REQUIRE(host(0, 1) == 2.0);
  REQUIRE(host(1, 0) == 3.0);
  REQUIRE(host(1, 1) == 4.0);
  REQUIRE_THROWS_WITH(
    pcms::detail::PlanConversion(*bound, NaturalCylindricalVector(),
                                 ValueBasis{pcms::csys::CreateCylindricalRZ(),
                                            ComponentScaling::Physical,
                                            pcms::values::Vector}),
    ContainsSubstring("not square"));
}

TEST_CASE("an evaluation through a map that changes the dimension takes an "
          "empty batch")
{
  pcms::UniformGrid<3> grid;
  grid.bot_left = {1.0, 0.0, -1.0};
  grid.edge_length = {1.0, 1.0, 2.0};
  grid.divisions = {2, 2, 2};
  const auto space =
    pcms::CreateLagrangeSpace(pcms::uniform_grid::CreateGeometry(
                                grid, pcms::csys::CreateCylindricalRThetaZ()),
                              1, 3);
  const auto map = pcms::CreateCoordinateEmbedding(
    pcms::csys::CreateCylindricalRZ(), pcms::csys::CreateCylindricalRThetaZ(),
    1, 0.3);
  const Kokkos::View<Real**, DeviceMemorySpace> none("none", 0, 2);
  const auto evaluator = space->CreatePointEvaluator<Real>(
    pcms::CreateMappedSpace(space, map)
      ->GetGeometry()
      ->Bind(pcms::test::MakeCoords(none, pcms::csys::CreateCylindricalRZ())));
  const ValueBasis covector{pcms::csys::CreateCylindricalRThetaZ(),
                            ComponentScaling::Natural, pcms::values::Covector};
  auto field = space->CreateFunction<Real>("f", covector);
  const ValueBasis out_basis = evaluator->OutputBasis(covector);
  Kokkos::View<Real**, DeviceMemorySpace> out("out", 0, 2);
  REQUIRE_NOTHROW(evaluator->Evaluate(
    field,
    ValueView<Real, DeviceMemorySpace>(out_basis, pcms::MakeRank2View(out))));
  REQUIRE_NOTHROW(
    evaluator->EvaluateTranspose(ValueView<const Real, DeviceMemorySpace>(
                                   out_basis, pcms::MakeConstRank2View(out)),
                                 field));
}

TEST_CASE("ValueView validates component counts and basis")
{
  auto data = pcms::test::CreateDeviceRank2View({1.0, 2.0}, 2);
  // A rank-1 value on a 3-dimensional system needs 3 components (per block:
  // values at points may hold several vectors per point).
  REQUIRE_THROWS_WITH(
    (ValueView<const Real, DeviceMemorySpace>(
      ValueBasis{pcms::csys::CreateCartesian(3), ComponentScaling::Physical,
                 pcms::values::Vector},
      pcms::MakeConstRank2View(data))),
    ContainsSubstring("a multiple of 3 components"));
  // Component count comes from the system's dimension: a 2-dimensional system
  // takes 2.
  REQUIRE_NOTHROW(ValueView<const Real, DeviceMemorySpace>(
    ValueBasis{pcms::csys::CreateCylindricalRZ(), ComponentScaling::Physical,
               pcms::values::Vector},
    pcms::MakeConstRank2View(data)));
  // Non-scalar values require a basis coordinate system.
  auto data3 = pcms::test::CreateDeviceRank2View({1.0, 2.0, 3.0}, 3);
  REQUIRE_THROWS_WITH(
    (ValueView<const Real, DeviceMemorySpace>(
      ValueBasis{nullptr, ComponentScaling::Physical, pcms::values::Vector},
      pcms::MakeConstRank2View(data3))),
    ContainsSubstring("basis coordinate system"));
  // Rank 0 (an empty signature) ignores the basis at any component count.
  REQUIRE_NOTHROW(ValueView<const Real, DeviceMemorySpace>(
    ValueBasis{}, pcms::MakeConstRank2View(data)));
}

TEST_CASE("value declarations reject rank > 2")
{
  std::vector<Real> flat(27, 0.0);
  auto data = pcms::test::CreateDeviceRank2View(flat, 27);
  REQUIRE_THROWS_WITH(
    (ValueView<const Real, DeviceMemorySpace>(
      ValueBasis{pcms::csys::CreateCartesian(3), ComponentScaling::Physical,
                 pcms::VarianceSignature{Variance::Contravariant,
                                         Variance::Contravariant,
                                         Variance::Contravariant}},
      pcms::MakeConstRank2View(data))),
    ContainsSubstring("rank-3"));
}

namespace
{

using DeviceValues = Kokkos::View<Real**, DeviceMemorySpace>;

pcms::Rank2View<Real, DeviceMemorySpace> MakeView(DeviceValues values)
{
  return pcms::MakeRank2View(values);
}

pcms::Rank2View<const Real, DeviceMemorySpace> MakeConstView(
  const DeviceValues& values)
{
  return pcms::MakeConstRank2View(values);
}

DeviceValues RandomValues(int rows, int columns, std::mt19937& engine)
{
  std::uniform_real_distribution<Real> uniform(-1.0, 1.0);
  DeviceValues values("values", rows, columns);
  const auto host = Kokkos::create_mirror_view(values);
  for (int p = 0; p < rows; ++p) {
    for (int c = 0; c < columns; ++c) {
      host(p, c) = uniform(engine);
    }
  }
  Kokkos::deep_copy(values, host);
  return values;
}

// A Jacobian [points][rows][columns]: the identity (where square) plus a
// perturbation, so that a square one is invertible.
Kokkos::View<Real***, DeviceMemorySpace> RandomJacobian(int n, int rows,
                                                        int columns,
                                                        std::mt19937& engine)
{
  std::uniform_real_distribution<Real> uniform(-0.4, 0.4);
  Kokkos::View<Real***, DeviceMemorySpace> jacobian("jacobian", n, rows,
                                                    columns);
  const auto host = Kokkos::create_mirror_view(jacobian);
  for (int p = 0; p < n; ++p) {
    for (int i = 0; i < rows; ++i) {
      for (int j = 0; j < columns; ++j) {
        host(p, i, j) = (i == j ? 1.0 : 0.0) + uniform(engine);
      }
    }
  }
  Kokkos::deep_copy(jacobian, host);
  return jacobian;
}

Real Pairing(const DeviceValues& a, const DeviceValues& b)
{
  const auto ha = Kokkos::create_mirror_view_and_copy(HostMemorySpace(), a);
  const auto hb = Kokkos::create_mirror_view_and_copy(HostMemorySpace(), b);
  Real sum = 0;
  for (size_t p = 0; p < ha.extent(0); ++p) {
    for (size_t c = 0; c < ha.extent(1); ++c) {
      sum += ha(p, c) * hb(p, c);
    }
  }
  return sum;
}

// A metric at each of `n` points: symmetric positive definite, random.
Kokkos::View<Real***, DeviceMemorySpace> RandomMetric(int n, int dim,
                                                      std::mt19937& engine)
{
  const auto a = RandomJacobian(n, dim, dim, engine);
  const auto ha = Kokkos::create_mirror_view_and_copy(HostMemorySpace(), a);
  Kokkos::View<Real***, DeviceMemorySpace> metric("metric", n, dim, dim);
  const auto host = Kokkos::create_mirror_view(metric);
  for (int p = 0; p < n; ++p) {
    for (int i = 0; i < dim; ++i) {
      for (int j = 0; j < dim; ++j) {
        host(p, i, j) = 0;
        for (int k = 0; k < dim; ++k) {
          host(p, i, j) += ha(p, k, i) * ha(p, k, j);
        }
      }
    }
  }
  Kokkos::deep_copy(metric, host);
  return metric;
}

template <typename V>
pcms::View<3, const Real, DeviceMemorySpace, Kokkos::layout_stride> Stride3(
  const V& v)
{
  return pcms::View<3, const Real, DeviceMemorySpace>(v.data(), v.extent(0),
                                                      v.extent(1), v.extent(2));
}

// The matrices and metrics of a conversion at the points.
struct Conversion
{
  pcms::detail::ValueConversion plan;
  pcms::detail::JacobianView jacobian;
  pcms::detail::MetricView in_metric;
  pcms::detail::MetricView out_metric;

  DeviceValues Apply(const DeviceValues& from, bool transpose) const
  {
    const auto& in = transpose ? plan.out : plan.in;
    const auto& out = transpose ? plan.in : plan.out;
    const auto blocks = from.extent(1) / in.system->Dimension();
    DeviceValues to("to", from.extent(0), blocks * out.system->Dimension());
    const auto inverse =
      jacobian.extent(0) > 0 && jacobian.extent(1) == jacobian.extent(2)
        ? pcms::detail::InvertMatrices(jacobian)
        : Kokkos::View<Real***, DeviceMemorySpace>{};
    pcms::detail::ApplyConversion(
      plan, jacobian, Stride3(inverse), Factors(in_metric), Factors(out_metric),
      std::nullopt, MakeConstView(from), MakeView(to), transpose);
    return to;
  }

  static pcms::detail::MetricFactors Factors(pcms::detail::MetricView metric)
  {
    return metric.extent(0) > 0 ? pcms::detail::ComputeMetricFactors(metric)
                                : pcms::detail::MetricFactors{};
  }
};

// <A v, w> = <v, A^T w> for random v and w; `blocks` values per point.
void CheckTranspose(const Conversion& conversion, int n, int blocks,
                    std::mt19937& engine)
{
  const int din = blocks * conversion.plan.in.system->Dimension();
  const int dout = blocks * conversion.plan.out.system->Dimension();
  const auto v = RandomValues(n, din, engine);
  const auto w = RandomValues(n, dout, engine);
  const Real lhs = Pairing(conversion.Apply(v, false), w);
  const Real rhs = Pairing(v, conversion.Apply(w, true));
  CHECK_THAT(lhs, WithinAbs(rhs, 1e-12 * (1 + std::abs(rhs))));
}

void CheckClose(const DeviceValues& a, const DeviceValues& b)
{
  const auto ha = Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, a);
  const auto hb = Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, b);
  REQUIRE(ha.extent(1) == hb.extent(1));
  for (size_t p = 0; p < ha.extent(0); ++p) {
    for (size_t c = 0; c < ha.extent(1); ++c) {
      CHECK_THAT(hb(p, c),
                 WithinAbs(ha(p, c), 1e-12 * (1 + std::abs(ha(p, c)))));
    }
  }
}

ValueBasis Basis(std::shared_ptr<const pcms::CoordinateSystem> system,
                 ComponentScaling scaling, pcms::VarianceSignature variance)
{
  return ValueBasis{std::move(system), scaling, variance};
}

} // namespace

TEST_CASE("PlanConversion: the steps between two bases", "[value_conversion]")
{
  using pcms::detail::PlanConversion;
  using pcms::values::Covector;
  using pcms::values::Vector;
  const auto cart2 = pcms::csys::CreateCartesian(2);
  const auto cart3 = pcms::csys::CreateCartesian(3);
  const auto cyl = pcms::csys::CreateCylindricalRThetaZ();
  const auto natural = ComponentScaling::Natural;
  const auto physical = ComponentScaling::Physical;

  SECTION("scalars and unchanged bases are the identity")
  {
    REQUIRE(
      PlanConversion(ValueBasis{}, ValueBasis{}, *cyl, cart3.get()).Identity());
    REQUIRE(PlanConversion(Basis(cyl, natural, Vector),
                           Basis(cyl, natural, Vector), *cyl, nullptr)
              .Identity());
    // an orthonormal system has no scale factors and an identity metric
    REQUIRE(PlanConversion(Basis(cart3, physical, Vector),
                           Basis(cart3, natural, Covector), *cart3, nullptr)
              .Identity());
  }
  SECTION("each step")
  {
    const auto to_natural = PlanConversion(
      Basis(cyl, physical, Vector), Basis(cyl, natural, Vector), *cyl, nullptr);
    REQUIRE(to_natural.to_natural);
    REQUIRE_FALSE(to_natural.to_physical);
    REQUIRE_FALSE(to_natural.pull_back);
    const auto flip =
      PlanConversion(Basis(cyl, natural, Vector), Basis(cyl, natural, Covector),
                     *cyl, nullptr);
    REQUIRE(flip.flip);
    REQUIRE_FALSE(flip.to_natural);
    // physical components flip through natural ones
    const auto physical_flip =
      PlanConversion(Basis(cyl, physical, Vector),
                     Basis(cyl, physical, Covector), *cyl, nullptr);
    REQUIRE((physical_flip.to_natural && physical_flip.flip &&
             physical_flip.to_physical));
    const auto through_map =
      PlanConversion(Basis(cyl, physical, Vector),
                     Basis(cart3, physical, Vector), *cyl, cart3.get());
    REQUIRE((through_map.to_natural && through_map.pull_back));
    REQUIRE_FALSE(through_map.to_physical);
    // values in the query system stay there
    const auto in_query =
      PlanConversion(Basis(cyl, physical, Vector), Basis(cyl, natural, Vector),
                     *cart3, cyl.get());
    REQUIRE(in_query.to_natural);
    REQUIRE_FALSE(in_query.pull_back);
  }
  SECTION("unreachable bases")
  {
    REQUIRE_THROWS_WITH(PlanConversion(ValueBasis{},
                                       Basis(cart3, natural, Vector), *cart3,
                                       nullptr),
                        ContainsSubstring("cannot be re-expressed as values "
                                          "of rank 1"));
    auto odd = Basis(cart3, physical, Vector);
    odd.parity = pcms::Parity::Odd;
    REQUIRE_THROWS_WITH(
      PlanConversion(odd, Basis(cart3, physical, Vector), *cart3, nullptr),
      ContainsSubstring("different parity"));
    REQUIRE_THROWS_WITH(
      PlanConversion(Basis(cyl, natural, pcms::values::Tensor),
                     Basis(cart3, natural, pcms::values::Tensor), *cyl,
                     cart3.get()),
      ContainsSubstring("cannot be converted yet"));
    REQUIRE_THROWS_WITH(PlanConversion(Basis(cart2, natural, Vector),
                                       Basis(cart3, natural, Vector), *cyl,
                                       cart3.get()),
                        ContainsSubstring("neither the located system"));
    REQUIRE_THROWS_WITH(PlanConversion(Basis(cart3, natural, Vector),
                                       Basis(cyl, natural, Vector), *cyl,
                                       cart3.get()),
                        ContainsSubstring("located system to the query "
                                          "system only"));
    REQUIRE_THROWS_WITH(PlanConversion(Basis(cart3, physical, Vector),
                                       Basis(cart2, physical, Vector), *cart3,
                                       cart2.get()),
                        ContainsSubstring("not square"));
    // covectors pull back through a rectangular Jacobian
    REQUIRE(PlanConversion(Basis(cart3, physical, Covector),
                           Basis(cart2, physical, Covector), *cart3,
                           cart2.get())
              .pull_back);
    const auto xi = pcms::csys::CreateParameterSystem("xi", 2);
    REQUIRE_THROWS_WITH(PlanConversion(Basis(xi, physical, Vector),
                                       Basis(xi, natural, Vector), *xi,
                                       nullptr),
                        ContainsSubstring("which it does not have"));
    REQUIRE_THROWS_WITH(PlanConversion(Basis(xi, natural, Vector),
                                       Basis(xi, natural, Covector), *xi,
                                       nullptr),
                        ContainsSubstring("vectors and covectors in"));
    // the query system's metric is the one the map pulls back from the
    // located system
    const auto xi3 = pcms::csys::CreateParameterSystem("xi", 3);
    REQUIRE_THROWS_WITH(PlanConversion(Basis(xi3, natural, Vector),
                                       Basis(cyl, physical, Vector), *xi3,
                                       cyl.get()),
                        ContainsSubstring("pulls back from"));
  }
}

TEST_CASE("ApplyConversion: the transpose and the steps", "[value_conversion]")
{
  std::mt19937 engine(7);
  const int n = 5;
  const auto cart2 = pcms::csys::CreateCartesian(2);
  const auto cart3 = pcms::csys::CreateCartesian(3);
  const auto cyl = pcms::csys::CreateCylindricalRThetaZ();
  // points of the coordinate systems: (R, theta, Z) with R > 0
  const auto cyl_points =
    pcms::test::CreateDeviceRank2View({1.0, 0.1, 0.0, 2.0, 0.2, 1.0, 0.5, 3.0,
                                       -1.0, 3.0, -2.0, 0.5, 1.5, 1.0, 0.0},
                                      3);
  // the metric of the cylindrical coordinate system at the points
  const auto g_cyl = cyl->Bind(MakeConstView(cyl_points));
  const auto square = RandomJacobian(n, 3, 3, engine);
  const auto wide = RandomJacobian(n, 3, 2, engine);
  const auto metric = RandomMetric(n, 3, engine);
  const auto natural = ComponentScaling::Natural;
  const auto physical = ComponentScaling::Physical;
  using pcms::detail::PlanConversion;
  using pcms::values::Covector;
  using pcms::values::Vector;

  SECTION("pull back, square")
  {
    for (const auto variance : {Vector, Covector}) {
      const Conversion c{PlanConversion(Basis(cart3, physical, variance),
                                        Basis(cart3, physical, variance),
                                        *cart3, cart3.get()),
                         Stride3(square)};
      CheckTranspose(c, n, 1, engine);
      CheckTranspose(c, n, 2, engine);
    }
  }
  SECTION("pull back, rectangular: covectors")
  {
    const Conversion c{PlanConversion(Basis(cart3, physical, Covector),
                                      Basis(cart2, physical, Covector), *cart3,
                                      cart2.get()),
                       Stride3(wide)};
    CheckTranspose(c, n, 1, engine);
    CheckTranspose(c, n, 3, engine);
  }
  SECTION("into and out of a coordinate system with scale factors")
  {
    for (const auto variance : {Vector, Covector}) {
      CheckTranspose(Conversion{PlanConversion(Basis(cart3, physical, variance),
                                               Basis(cyl, physical, variance),
                                               *cart3, cyl.get()),
                                Stride3(square),
                                {},
                                g_cyl->Metric()},
                     n, 1, engine);
      CheckTranspose(Conversion{PlanConversion(Basis(cyl, physical, variance),
                                               Basis(cart3, physical, variance),
                                               *cyl, cart3.get()),
                                Stride3(square), g_cyl->Metric()},
                     n, 1, engine);
    }
  }
  SECTION("vectors and covectors by a metric")
  {
    for (const auto scaling : {natural, physical}) {
      for (const auto variance : {Vector, Covector}) {
        const auto other = variance == Vector ? Covector : Vector;
        const auto plan =
          PlanConversion(Basis(cyl, scaling, variance),
                         Basis(cyl, scaling, other), *cyl, nullptr);
        const Conversion c{plan, {}, Stride3(metric), Stride3(metric)};
        CheckTranspose(c, n, 1, engine);
        CheckTranspose(c, n, 2, engine);
        // the round trip is the identity
        const auto v = RandomValues(n, 3, engine);
        const Conversion back{PlanConversion(plan.out, plan.in, *cyl, nullptr),
                              {},
                              Stride3(metric),
                              Stride3(metric)};
        CheckClose(v, back.Apply(c.Apply(v, false), false));
      }
    }
    // a natural vector at R = 2 lowers to (v_R, 4 v_theta, v_Z)
    const auto lower =
      PlanConversion(Basis(cyl, natural, Vector), Basis(cyl, natural, Covector),
                     *cyl, nullptr);
    const auto v =
      pcms::test::CreateDeviceRank2View({1.0, 2.0, 3.0, 1.0, 2.0, 3.0, 1.0, 2.0,
                                         3.0, 1.0, 2.0, 3.0, 1.0, 2.0, 3.0},
                                        3);
    const auto host = Kokkos::create_mirror_view_and_copy(
      HostMemorySpace{},
      Conversion{lower, {}, g_cyl->Metric(), g_cyl->Metric()}.Apply(v, false));
    REQUIRE_THAT(host(1, 0), WithinAbs(1.0, pcms::test::ExactTol));
    REQUIRE_THAT(host(1, 1), WithinAbs(8.0, pcms::test::ExactTol));
    REQUIRE_THAT(host(1, 2), WithinAbs(3.0, pcms::test::ExactTol));
  }
  SECTION("physical and natural components")
  {
    for (const auto variance : {Vector, Covector}) {
      const Conversion c{PlanConversion(Basis(cyl, natural, variance),
                                        Basis(cyl, physical, variance), *cyl,
                                        nullptr),
                         {},
                         {},
                         g_cyl->Metric()};
      CheckTranspose(c, n, 1, engine);
      CheckTranspose(c, n, 3, engine);
    }
    // a natural covector at R = 2: the theta component is divided by R
    auto values =
      pcms::test::CreateDeviceRank2View({1.0, 2.0, 3.0, 1.0, 2.0, 3.0, 1.0, 2.0,
                                         3.0, 1.0, 2.0, 3.0, 1.0, 2.0, 3.0},
                                        3);
    pcms::detail::ApplyConversion(
      PlanConversion(Basis(cyl, natural, Covector),
                     Basis(cyl, physical, Covector), *cyl, nullptr),
      {}, {}, {}, pcms::detail::ComputeMetricFactors(g_cyl->Metric()),
      std::nullopt, MakeConstView(values), MakeView(values), false);
    auto host =
      pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(values));
    REQUIRE_THAT(host(1, 0), WithinAbs(1.0, pcms::test::ExactTol));
    REQUIRE_THAT(host(1, 1), WithinAbs(1.0, pcms::test::ExactTol));
    REQUIRE_THAT(host(1, 2), WithinAbs(3.0, pcms::test::ExactTol));
  }
  SECTION("the steps of one conversion are the conversions one by one")
  {
    for (const auto variance : {Vector, Covector}) {
      const auto in = Basis(cyl, physical, variance);
      const auto mid = Basis(cyl, natural, variance);
      const auto out = Basis(cart3, physical, variance);
      const Conversion to_natural{
        PlanConversion(in, mid, *cyl, nullptr), {}, g_cyl->Metric()};
      const Conversion pullback{PlanConversion(mid, out, *cyl, cart3.get()),
                                Stride3(square)};
      const Conversion both{PlanConversion(in, out, *cyl, cart3.get()),
                            Stride3(square), g_cyl->Metric()};
      const auto v = RandomValues(n, 3, engine);
      CheckClose(pullback.Apply(to_natural.Apply(v, false), false),
                 both.Apply(v, false));
    }
  }
}

TEST_CASE("detail::ConvertValues: the found points only, and the "
          "transpose",
          "[value_conversion]")
{
  const auto cyl = pcms::csys::CreateCylindricalRThetaZ();
  using pcms::values::Vector;

  SECTION("the rows of the missing points are not written")
  {
    pcms::UniformGrid<3> grid;
    grid.bot_left = {1.0, -1.0, -1.0};
    grid.edge_length = {2.0, 2.0, 2.0};
    grid.divisions = {1, 1, 1};
    // R = 0.5 is outside the grid
    auto points =
      pcms::test::CreateDeviceRank2View({2.0, 0.3, 0.0, 0.5, 0.0, 0.0}, 3);
    const auto bound = pcms::uniform_grid::CreateGeometry(grid, cyl)->Bind(
      pcms::test::MakeCoords(points, cyl),
      pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL, -7.0});
    REQUIRE(bound->MissingPoints().extent(0) == 1);
    auto values =
      pcms::test::CreateDeviceRank2View({1.0, 1.0, 1.0, 5.0, 5.0, 5.0}, 3);
    ConvertInPlace(*bound, Basis(cyl, ComponentScaling::Natural, Vector),
                   Basis(cyl, ComponentScaling::Physical, Vector), values);
    auto host =
      pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(values));
    REQUIRE_THAT(host(0, 1), WithinAbs(2.0, pcms::test::ExactTol));
    for (int c = 0; c < 3; ++c) {
      REQUIRE(host(1, c) == 5.0);
    }
  }
  SECTION("ConvertValuesTranspose is the transpose of ConvertValues")
  {
    std::mt19937 engine(3);
    const int n = 4;
    auto xyz = RandomValues(n, 3, engine);
    const auto bound = BindThrough(pcms::CreateCartesianToCylindrical(), xyz);
    for (const auto variance : {Vector, pcms::values::Covector}) {
      const auto in = Basis(cyl, ComponentScaling::Physical, variance);
      const auto out = Basis(pcms::csys::CreateCartesian(3),
                             ComponentScaling::Natural, variance);
      const auto v = RandomValues(n, 6, engine);
      const auto w = RandomValues(n, 6, engine);
      DeviceValues av("av", n, 6);
      DeviceValues atw("atw", n, 6);
      pcms::detail::ConvertValues(
        *bound, ValueView<const Real, DeviceMemorySpace>(in, MakeConstView(v)),
        ValueView<Real, DeviceMemorySpace>(out, MakeView(av)));
      pcms::detail::ConvertValuesTranspose(
        *bound, ValueView<const Real, DeviceMemorySpace>(out, MakeConstView(w)),
        ValueView<Real, DeviceMemorySpace>(in, MakeView(atw)));
      const Real lhs = Pairing(av, w);
      const Real rhs = Pairing(v, atw);
      CHECK_THAT(lhs, WithinAbs(rhs, 1e-12 * (1 + std::abs(rhs))));
    }
  }
}

TEST_CASE("detail::ConvertValues: the query system's metric is the one "
          "the map pulls back",
          "[value_conversion]")
{
  using pcms::values::Vector;
  const auto cyl = pcms::csys::CreateCylindricalRThetaZ();
  const auto cart = pcms::csys::CreateCartesian(3);
  const std::vector<Real> rtz = {1.0, 0.3, 0.5, 2.0, 1.2, -1.0, 0.5, -2.5, 0.0};
  auto points = pcms::test::CreateDeviceRank2View(rtz, 3);

  // J^T J of the map to Cartesian points is the cylindrical metric
  const auto map = pcms::CreateCylindricalToCartesian()->Bind(
    pcms::test::MakeCoords(points, cyl));
  const auto pulled = pcms::detail::PullbackMetric(
    pcms::detail::Jacobian(*map),
    cart->Bind(pcms::MakeConstRank2View(pcms::detail::Mapped(*map)))->Metric());
  const auto closed = cyl->Bind(MakeConstView(points));
  const auto g = closed->Metric();
  DeviceValues closed_values("closed", 3, 9);
  Kokkos::parallel_for(
    "copy_metric",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0}, {3, 9}),
    KOKKOS_LAMBDA(const int64_t p, const int64_t k) {
      closed_values(p, k) = g(p, k / 3, k % 3);
    });
  const auto a = Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, pulled);
  const auto b =
    Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, closed_values);
  for (int p = 0; p < 3; ++p) {
    for (int k = 0; k < 9; ++k) {
      CHECK_THAT(a(p, k / 3, k % 3), WithinAbs(b(p, k), 1e-14));
    }
  }

  // physical cylindrical components of Cartesian vectors at the query points
  const auto bound = BindThrough(pcms::CreateCylindricalToCartesian(), points);
  const std::vector<Real> v = {1.0, 2.0, 3.0, -1.0, 0.5, 2.0, 0.3, -0.7, 1.0};
  auto values = pcms::test::CreateDeviceRank2View(v, 3);
  ConvertInPlace(*bound, Basis(cart, ComponentScaling::Physical, Vector),
                 Basis(cyl, ComponentScaling::Physical, Vector), values);
  auto host =
    pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(values));
  for (std::size_t p = 0; p < 3; ++p) {
    CAPTURE(p);
    const Real c = std::cos(rtz[3 * p + 1]);
    const Real s = std::sin(rtz[3 * p + 1]);
    REQUIRE_THAT(host(p, 0), WithinAbs(c * v[3 * p] + s * v[3 * p + 1],
                                       pcms::test::ExactTol));
    REQUIRE_THAT(host(p, 1), WithinAbs(-s * v[3 * p] + c * v[3 * p + 1],
                                       pcms::test::ExactTol));
    REQUIRE_THAT(host(p, 2), WithinAbs(v[3 * p + 2], pcms::test::ExactTol));
  }
  // natural to physical in the query system: the theta component times R
  auto natural = pcms::test::CreateDeviceRank2View(
    {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}, 3);
  ConvertInPlace(*bound, Basis(cyl, ComponentScaling::Natural, Vector),
                 Basis(cyl, ComponentScaling::Physical, Vector), natural);
  auto scaled =
    pcms::test::CopyCoordinatesToHost(pcms::MakeConstRank2View(natural));
  for (std::size_t p = 0; p < 3; ++p) {
    REQUIRE_THAT(scaled(p, 1), WithinAbs(rtz[3 * p], pcms::test::ExactTol));
    REQUIRE_THAT(scaled(p, 0), WithinAbs(1.0, pcms::test::ExactTol));
  }
}
