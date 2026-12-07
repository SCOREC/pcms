#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <Kokkos_Core.hpp>
#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/field/coordinate_map.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/field/query_points.hpp>
#include <pcms/field/value_array.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#include "field_test_utils.hpp"
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

using Catch::Matchers::WithinAbs;
using pcms::ComponentScaling;
using pcms::DeviceMemorySpace;
using pcms::Real;
using pcms::ValueArray;
using pcms::ValueBasis;

namespace
{

// a cylindrical grid around the test points
std::shared_ptr<const pcms::FunctionSpace> CylindricalSpace()
{
  pcms::UniformGrid<3> grid;
  grid.bot_left = {0.0, -std::numbers::pi, -2.0};
  grid.edge_length = {3.0, 2 * std::numbers::pi, 4.0};
  grid.divisions = {1, 1, 1};
  return pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(grid,
                                       pcms::csys::CreateCylindricalRThetaZ()),
    1, 3);
}

pcms::Function<Real> ETheta(const pcms::FunctionSpace& space)
{
  auto e_theta =
    space.CreateFunction<Real>("e_theta", ValueBasis::PhysicalVector());
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/,
                                    const pcms::AnalyticValue& v) {
                        v(0) = 0.0;
                        v(1) = 1.0;
                        v(2) = 0.0;
                      },
                      e_theta),
                    e_theta);
  return e_theta;
}

const std::vector<Real> Xyz{1.0, 0.0, 0.5, 0.0, 2.0, -1.0, 1.0, 1.0, 0.0};

// rows of (-sin theta, cos theta, 0) at Xyz
void RequireCartesianETheta(const ValueArray<Real, DeviceMemorySpace>& values)
{
  const auto host = pcms::CopyToHost(values);
  REQUIRE(host.GetBasis() == values.GetBasis());
  const auto v = host.GetValues();
  REQUIRE(v.extent(0) == Xyz.size() / 3);
  for (std::size_t i = 0; i < v.extent(0); ++i) {
    const Real theta = std::atan2(Xyz[3 * i + 1], Xyz[3 * i]);
    REQUIRE_THAT(v(i, 0), WithinAbs(-std::sin(theta), 1e-12));
    REQUIRE_THAT(v(i, 1), WithinAbs(std::cos(theta), 1e-12));
    REQUIRE_THAT(v(i, 2), WithinAbs(0.0, 1e-12));
  }
}

} // namespace

TEST_CASE("ValueBasis shorthands")
{
  const auto cartesian = pcms::csys::CreateCartesian(3);
  REQUIRE(ValueBasis::Scalar() == ValueBasis{});
  REQUIRE(
    ValueBasis::PhysicalVector(cartesian) ==
    ValueBasis{cartesian, ComponentScaling::Physical, pcms::values::Vector});
  REQUIRE(
    ValueBasis::NaturalVector(cartesian) ==
    ValueBasis{cartesian, ComponentScaling::Natural, pcms::values::Vector});
  REQUIRE(
    ValueBasis::PhysicalCovector(cartesian) ==
    ValueBasis{cartesian, ComponentScaling::Physical, pcms::values::Covector});
  const auto natural = ValueBasis::NaturalCovector();
  REQUIRE(natural.system == nullptr);
  REQUIRE(natural.scaling == ComponentScaling::Natural);
  REQUIRE(natural.variance == pcms::values::Covector);
}

TEST_CASE("ValueArray owns its values; copies share them")
{
  const auto basis = ValueBasis::PhysicalVector(pcms::csys::CreateCartesian(2));
  const ValueArray<Real, DeviceMemorySpace> array(basis, 3, 4);
  REQUIRE(array.GetBasis() == basis);
  REQUIRE(array.extent(0) == 3);
  REQUIRE(array.extent(1) == 4);
  const auto copy = array;
  const auto values = copy.GetValues();
  Kokkos::parallel_for(
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0}, {3, 4}),
    KOKKOS_LAMBDA(int i, int c) { values(i, c) = 10.0 * i + c; });
  const pcms::ValueView<const Real, DeviceMemorySpace> view = array;
  const auto host = pcms::CopyToHost(view);
  REQUIRE(host.GetBasis() == basis);
  REQUIRE(host.GetValues()(0, 0) == 0.0);
  REQUIRE(host.GetValues()(2, 3) == 23.0);
  REQUIRE(pcms::CopyToHost(pcms::CopyToHost(view)).GetValues()(1, 2) == 12.0);
  REQUIRE_THROWS_AS((ValueArray<Real, DeviceMemorySpace>(basis, 3, 3)),
                    pcms::pcms_error);
}

TEST_CASE("PointEvaluator creates and returns its outputs")
{
  const auto space = CylindricalSpace();
  const auto e_theta = ETheta(*space);
  const auto cartesian = pcms::csys::CreateCartesian(3);
  const auto mapped =
    pcms::CreateMappedSpace(space, pcms::CreateCartesianToCylindrical());
  const auto xyz = pcms::test::CreateDeviceRank2View(Xyz, 3);
  const auto evaluator = mapped->CreatePointEvaluator<Real>(
    mapped->GetGeometry()->Bind(pcms::test::MakeCoords(xyz, cartesian)));

  REQUIRE(evaluator->OutputBasis(e_theta) ==
          ValueBasis::PhysicalVector(cartesian));
  const auto output = evaluator->CreateOutput(e_theta);
  REQUIRE(output.GetBasis() == ValueBasis::PhysicalVector(cartesian));
  REQUIRE(output.extent(0) == 3);
  REQUIRE(output.extent(1) == 3);
  evaluator->Evaluate(e_theta, output);
  RequireCartesianETheta(output);
  RequireCartesianETheta(evaluator->Evaluate(e_theta));

  // an unset system is the query points'
  const auto natural =
    evaluator->CreateOutput(e_theta, ValueBasis::NaturalVector());
  REQUIRE(natural.GetBasis() == ValueBasis::NaturalVector(cartesian));
  RequireCartesianETheta(
    evaluator->EvaluateInBasis(e_theta, ValueBasis::PhysicalVector()));

  const auto cylindrical = pcms::CopyToHost(evaluator->EvaluateInBasis(
    e_theta,
    ValueBasis::PhysicalVector(pcms::csys::CreateCylindricalRThetaZ())));
  for (int i = 0; i < 3; ++i) {
    REQUIRE_THAT(cylindrical.GetValues()(i, 0), WithinAbs(0.0, 1e-12));
    REQUIRE_THAT(cylindrical.GetValues()(i, 1), WithinAbs(1.0, 1e-12));
  }

  REQUIRE_THROWS_AS(
    evaluator->CreateOutput(
      e_theta, ValueBasis::PhysicalVector(pcms::csys::CreateCartesian(2))),
    pcms::pcms_error);
  REQUIRE_THROWS_AS(evaluator->CreateOutput(e_theta, ValueBasis::Scalar()),
                    pcms::pcms_error);
}

TEST_CASE("QueryPoints creates and returns its outputs")
{
  const auto space = CylindricalSpace();
  const auto e_theta = ETheta(*space);
  const auto cartesian = pcms::csys::CreateCartesian(3);
  const auto xyz = pcms::test::CreateDeviceRank2View(Xyz, 3);

  // points in another system: the space seen through a map from it
  pcms::QueryPoints query(
    pcms::CreateMappedSpace(space, pcms::CreateCartesianToCylindrical())
      ->GetGeometry());
  REQUIRE_THROWS_AS((void)query.CreateOutput(e_theta), pcms::pcms_error);
  query.Locate(pcms::test::MakeCoords(xyz, cartesian));
  const auto output = query.CreateOutput(e_theta);
  REQUIRE(output.GetBasis() == ValueBasis::PhysicalVector(cartesian));
  query.Evaluate(e_theta, output);
  RequireCartesianETheta(output);
  RequireCartesianETheta(query.Evaluate(e_theta));

  const auto two = pcms::test::CreateDeviceRank2View({1.0, 0.0, 0.5}, 3);
  query.Locate(pcms::test::MakeCoords(two, cartesian));
  REQUIRE_THROWS_AS(query.Evaluate(e_theta, output), std::invalid_argument);
  REQUIRE(query.CreateOutput(e_theta).extent(0) == 1);
  REQUIRE(query.Evaluate(e_theta).extent(0) == 1);
}

TEST_CASE("Evaluate at points returns the values")
{
  const auto space = CylindricalSpace();
  const auto e_theta = ETheta(*space);
  const auto rtz =
    pcms::test::CreateDeviceRank2View({1.0, 0.3, 0.5, 2.0, -1.0, -1.0}, 3);
  const auto values = pcms::CopyToHost(pcms::Evaluate(
    e_theta,
    pcms::test::MakeCoords(rtz, pcms::csys::CreateCylindricalRThetaZ())));
  REQUIRE(values.GetBasis() == e_theta.GetData().GetValueBasis());
  REQUIRE(values.extent(0) == 2);
  for (int i = 0; i < 2; ++i) {
    REQUIRE_THAT(values.GetValues()(i, 1), WithinAbs(1.0, 1e-12));
  }
}
