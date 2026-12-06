#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "evaluator_test_utils.hpp"
#include "pcms/configuration.hpp"
#include "pcms/field/detail/field_ops.hpp"
#include "pcms/field/units.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/transfer/copy.hpp"
#include "pcms/transfer/projection.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/transfer/projection.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/coordinate_systems/cylindrical.hpp"
#include <memory>
#include <optional>
#include <utility>
#include <vector>

using Catch::Approx;
using Catch::Matchers::ContainsSubstring;
using pcms::Real;
using pcms::Units;
using pcms::UnitSyntax;

namespace
{

bool SameDimensions(const Units& a, const Units& b)
{
  return pcms::detail::SameDimensions(a, b);
}

constexpr bool UnitsEnabled =
#ifdef PCMS_ENABLE_UNITS
  true;
#else
  false;
#endif

pcms::ValueBasis Basis(const char* units)
{
  pcms::ValueBasis basis;
  if (units != nullptr) {
    basis.units = Units::Parse(units);
  }
  return basis;
}

// P1 on `cells` cells of [0, 1]
std::shared_ptr<const pcms::FunctionSpace> Space(int cells)
{
  pcms::UniformGrid<1> grid;
  grid.bot_left = {0.0};
  grid.edge_length = {1.0};
  grid.divisions = {cells};
  return pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(grid, pcms::csys::CreateCartesian(1)), 1,
    1);
}

// A copy, an interpolator and the projections between P1 spaces of [0, 1]
struct Transfers
{
  std::shared_ptr<const pcms::FunctionSpace> source_space = Space(8);
  std::shared_ptr<const pcms::FunctionSpace> target_space = Space(16);
  std::vector<
    std::pair<const char*, std::unique_ptr<pcms::TransferOperator<Real>>>>
    operators;

  Transfers()
  {
    operators.emplace_back("copy",
                           pcms::CreateCopy<Real>(source_space, source_space));
    operators.emplace_back("interpolator", pcms::CreateInterpolator<Real>(
                                             source_space, target_space));
    operators.emplace_back("projection",
                           pcms::CreateProjection(source_space, target_space));
    pcms::ProjectionOptions lumped;
    lumped.mass.type = pcms::MassMatrixType::Lumped;
    operators.emplace_back(
      "lumped projection",
      pcms::CreateProjection(source_space, target_space, lumped));
    pcms::ProjectionOptions control_variate;
    control_variate.control_variate =
      pcms::CreateInterpolator<Real>(source_space, target_space);
    operators.emplace_back(
      "control variate projection",
      pcms::CreateProjection(source_space, target_space, control_variate));
  }

  [[nodiscard]] const pcms::FunctionSpace& TargetOf(std::size_t index) const
  {
    return index == 0 ? *source_space : *target_space;
  }
};

void RequireAll(const std::vector<Real>& values, Real expected)
{
  for (const Real v : values) {
    REQUIRE(v == Approx(expected).epsilon(1e-9));
  }
}

} // namespace

TEST_CASE("Units keep what they are given, whatever the build", "[units]")
{
  REQUIRE_THROWS_AS(Units::Parse(""), pcms::pcms_error);
  REQUIRE_THROWS_AS(Units::Parse("  "), pcms::pcms_error);
  REQUIRE_NOTHROW(Units::Parse("T"));
  REQUIRE_NOTHROW(Units::Parse(" T "));
}

#ifndef PCMS_ENABLE_UNITS
TEST_CASE("Units without a units library are their text", "[units]")
{
  REQUIRE(Units::Parse("  kg/(A*s^2) ").ToString() == "kg/(A*s^2)");
  REQUIRE(Units::Parse("not a unit").ToString() == "not a unit");
  REQUIRE(Units::Parse("m2 s-1", UnitSyntax::CF).ToString() == "m2 s-1");
  REQUIRE(Units::Parse("mixed", UnitSyntax::IMAS).ToString() == "mixed");
  REQUIRE(Units::Parse("T") == Units::Parse("m"));
  REQUIRE(Basis("T") == Basis("m"));
}
#else
TEST_CASE("Units parse SI, IMAS and fusion notations", "[units]")
{
  REQUIRE(Units::Parse("T") == Units::Parse("kg/(A*s^2)"));
  REQUIRE(Units::Parse("Tesla") == Units::Parse("T"));
  REQUIRE(Units::Parse("m/s") == Units::Parse("m.s^-1"));
  REQUIRE(Units::Parse("A.m^-2") == Units::Parse("A/m^2"));
  REQUIRE(Units::Parse("m^-3") == Units::Parse("1/m^3"));
  REQUIRE(SameDimensions(Units::Parse("  eV "), Units::Parse("J")));
  REQUIRE_FALSE(Units::Parse("eV") == Units::Parse("J"));
}

TEST_CASE("Units compare dimensions, scale and offset", "[units]")
{
  const auto tesla = Units::Parse("T");
  const auto gauss = Units::Parse("gauss");
  REQUIRE(SameDimensions(tesla, gauss));
  REQUIRE_FALSE(tesla == gauss);
  REQUIRE_FALSE(SameDimensions(tesla, Units::Parse("m")));
  REQUIRE(SameDimensions(Units::Parse("degC"), Units::Parse("K")));
  REQUIRE_FALSE(Units::Parse("degC") == Units::Parse("K"));
}

TEST_CASE("Units convert by a scale and an offset", "[units]")
{
  REQUIRE(pcms::detail::ConvertUnits(2, Units::Parse("gauss"),
                                     Units::Parse("T")) == Approx(2e-4));
  REQUIRE(pcms::detail::ConvertUnits(1, Units::Parse("degC"),
                                     Units::Parse("K")) == Approx(274.15));
}

TEST_CASE("Units round-trip through ToString", "[units]")
{
  for (const char* text : {"T", "gauss", "m/s", "A/m^2", "eV", "1/m^3", "Pa"}) {
    const auto units = Units::Parse(text);
    REQUIRE(Units::Parse(units.ToString()) == units);
  }
}

TEST_CASE("Units parse CF strings", "[units]")
{
  REQUIRE(Units::Parse("m2 s-1", UnitSyntax::CF) == Units::Parse("m^2/s"));
  REQUIRE(Units::Parse("J kg-1 K-1", UnitSyntax::CF) ==
          Units::Parse("J/(kg*K)"));
  REQUIRE(Units::Parse("kg m-2 s-1", UnitSyntax::CF) ==
          Units::Parse("kg/(m^2*s)"));
  // Without the CF syntax LLNL/units reads this as 1/mol^2.
  REQUIRE(Units::Parse("mol mol-1", UnitSyntax::CF) == Units::Parse("1"));
  REQUIRE(Units::Parse("degrees_Celsius", UnitSyntax::CF) ==
          Units::Parse("degC"));
  REQUIRE_THROWS_AS(Units::Parse("days since 2000-01-01", UnitSyntax::CF),
                    pcms::pcms_error);
}

TEST_CASE("Units parse IMAS strings", "[units]")
{
  REQUIRE(Units::Parse("-", UnitSyntax::IMAS) == Units::Parse("1"));
  REQUIRE(Units::Parse("W.m^-3", UnitSyntax::IMAS) == Units::Parse("W/m^3"));
  REQUIRE_THROWS_WITH(Units::Parse("mixed", UnitSyntax::IMAS),
                      ContainsSubstring("leave the units unspecified"));
  REQUIRE_THROWS_AS(Units::Parse("as_parent", UnitSyntax::IMAS),
                    pcms::pcms_error);
}

TEST_CASE("Units reject what is not a unit", "[units]")
{
  REQUIRE_THROWS_AS(Units::Parse("-"), pcms::pcms_error);
  REQUIRE_THROWS_WITH(Units::Parse("UNITLESS"),
                      ContainsSubstring("\"UNITLESS\" is not a unit"));
}

TEST_CASE("Value bases compare units", "[units]")
{
  const auto tesla = Basis("T");
  REQUIRE(tesla == Basis("kg/(A*s^2)"));
  REQUIRE(tesla == Basis(nullptr));
  REQUIRE(Basis(nullptr) == tesla);
  REQUIRE(pcms::detail::UnitsMismatch(tesla, Basis(nullptr)).empty());
  REQUIRE_FALSE(tesla == Basis("m"));
  REQUIRE_THAT(pcms::detail::UnitsMismatch(tesla, Basis("m")),
               ContainsSubstring("units [T] and [m]") &&
                 ContainsSubstring("different dimensions"));
  REQUIRE_FALSE(Basis("gauss") == tesla);
  REQUIRE_THAT(pcms::detail::UnitsMismatch(Basis("gauss"), tesla),
               ContainsSubstring("differ in scale or offset"));
}
#endif // PCMS_ENABLE_UNITS

TEST_CASE("Transfers convert units", "[units]")
{
  const Transfers transfers;
  for (std::size_t i = 0; i < transfers.operators.size(); ++i) {
    const auto& [name, op] = transfers.operators[i];
    CAPTURE(name);
    const auto run = [&](const char* source_units, const char* target_units) {
      auto source = transfers.source_space->CreateFunction<Real>(
        "source", Basis(source_units));
      pcms::test::SetDofs(source, std::vector<Real>(9, 2.0));
      auto target = transfers.TargetOf(i).CreateFunction<Real>(
        "target", Basis(target_units));
      op->Apply(source, target);
      return pcms::test::GetDofs(target);
    };

    RequireAll(run(nullptr, nullptr), 2);
    RequireAll(run("T", nullptr), 2);
    RequireAll(run(nullptr, "T"), 2);
    RequireAll(run("T", "kg/(A*s^2)"), 2);
    if constexpr (UnitsEnabled) {
      RequireAll(run("gauss", "T"), 2e-4);
      RequireAll(run("degC", "K"), 275.15);
      REQUIRE_THROWS_WITH(run("T", "m"),
                          ContainsSubstring("units [T] and [m]") &&
                            ContainsSubstring("different dimensions"));
    } else {
      RequireAll(run("T", "m"), 2);
    }
  }
}

TEST_CASE("ApplyTranspose converts units", "[units]")
{
  const Transfers transfers;
  // the interpolator and the projections have a transpose
  for (std::size_t i = 1; i < transfers.operators.size(); ++i) {
    const auto& [name, op] = transfers.operators[i];
    CAPTURE(name);
    REQUIRE(op->SupportsTranspose());
    const auto run = [&](const char* loads_units,
                         const char* functional_units) {
      auto loads = transfers.target_space->CreateFunction<Real>(
        "loads", Basis(loads_units));
      pcms::test::SetDofs(loads, pcms::test::Pseudo(17, 3));
      auto functional = transfers.source_space->CreateFunction<Real>(
        "functional", Basis(functional_units));
      op->ApplyTranspose(loads, functional);
      return pcms::test::GetDofs(functional);
    };

    const auto plain = run(nullptr, nullptr);
    REQUIRE(run("N", "kg*m/s^2") == plain);
    if constexpr (UnitsEnabled) {
      // the adjoint of Apply, which scales dyn to N by 1e-5
      const auto scaled = run("N", "dyn");
      for (std::size_t k = 0; k < plain.size(); ++k) {
        REQUIRE(scaled[k] == Approx(1e-5 * plain[k]).margin(1e-14));
      }
      REQUIRE_THROWS_WITH(run("N", "m"),
                          ContainsSubstring("different dimensions"));
      REQUIRE_THROWS_WITH(run("degC", "K"),
                          ContainsSubstring("offset, which has no transpose"));
    } else {
      REQUIRE(run("N", "m") == plain);
    }
  }
}

TEST_CASE("A copy converts units with the components", "[units]")
{
  // physical components of a vector field on (R, theta, Z) from natural ones
  pcms::UniformGrid<3> grid;
  grid.bot_left = {1.0, 0.0, 0.0};
  grid.edge_length = {1.0, 1.0, 1.0};
  grid.divisions = {2, 2, 2};
  const auto space =
    pcms::CreateLagrangeSpace(pcms::uniform_grid::CreateGeometry(
                                grid, pcms::csys::CreateCylindricalRThetaZ()),
                              1, 3);
  const auto basis = [&](pcms::ComponentScaling scaling, const char* units) {
    auto b = Basis(units);
    b.scaling = scaling;
    b.variance = pcms::values::Vector;
    return b;
  };
  auto source = space->CreateFunction<Real>(
    "v", basis(pcms::ComponentScaling::Natural, "cm/s"));
  const auto holders =
    static_cast<std::size_t>(space->GetLayout()->GetNumDofHolder());
  std::vector<Real> dofs;
  for (std::size_t h = 0; h < holders; ++h) {
    dofs.insert(dofs.end(), {1.0, 1.0, 1.0});
  }
  pcms::test::SetDofs(source, dofs);
  auto target = space->CreateFunction<Real>(
    "w", basis(pcms::ComponentScaling::Physical, "m/s"));
  pcms::CreateCopy<Real>(space, space)->Apply(source, target);

  const auto r = pcms::test::CopyCoordinatesToHost(
    space->GetLayout()->GetDOFHolderCoordinates().GetValues());
  const auto w = pcms::test::GetDofs(target);
  const Real scale = UnitsEnabled ? 0.01 : 1.0;
  for (std::size_t h = 0; h < holders; ++h) {
    CAPTURE(h);
    REQUIRE(w[3 * h] == Approx(scale));
    REQUIRE(w[3 * h + 1] == Approx(scale * r(h, 0)));
    REQUIRE(w[3 * h + 2] == Approx(scale));
  }
}

TEST_CASE("Field operations and tagged writes refuse other units", "[units]")
{
  const auto space = Space(4);
  auto tesla = space->CreateFunction<Real>("b", Basis("T"));
  auto gauss = space->CreateFunction<Real>("c", Basis("gauss"));
  auto plain = space->CreateFunction<Real>("d");
  REQUIRE_NOTHROW(pcms::detail::Scale(Real(2), tesla, plain));
  Kokkos::View<Real**, pcms::HostMemorySpace> values("v", 5, 1);
  const pcms::ValueView<const Real, pcms::HostMemorySpace> in_gauss(
    Basis("gauss"), pcms::MakeConstRank2View(values));
  if constexpr (UnitsEnabled) {
    REQUIRE_THROWS_WITH(pcms::detail::Scale(Real(2), tesla, gauss),
                        ContainsSubstring("value bases differ: units [T]") &&
                          ContainsSubstring("differ in scale or offset"));
    REQUIRE_THROWS_WITH(tesla.SetDOFHolderDataHost(in_gauss),
                        ContainsSubstring("does not match") &&
                          ContainsSubstring("units [") &&
                          ContainsSubstring("differ in scale or offset"));
  } else {
    REQUIRE_NOTHROW(pcms::detail::Scale(Real(2), tesla, gauss));
    REQUIRE_NOTHROW(tesla.SetDOFHolderDataHost(in_gauss));
  }
}

TEST_CASE("A transfer keeps the target's units", "[units]")
{
  const Transfers transfers;
  auto source = transfers.source_space->CreateFunction<Real>("s", Basis("eV"));
  pcms::test::SetDofs(source, std::vector<Real>(9, 1.0));
  auto target = transfers.target_space->CreateFunction<Real>("t");
  transfers.operators[1].second->Apply(source, target);
  REQUIRE_FALSE(target.GetData().GetValueBasis().units.has_value());
  RequireAll(pcms::test::GetDofs(target), 1);
}

TEST_CASE("A derivative has no units", "[units]")
{
  REQUIRE_FALSE(pcms::detail::CovariantDerivativeBasis(
                  Basis("T"), pcms::csys::CreateCartesian(1))
                  .units.has_value());
  REQUIRE_FALSE(pcms::detail::PartialDerivativeBasis(
                  Basis("T"), pcms::csys::CreateCartesian(1))
                  .units.has_value());
}
