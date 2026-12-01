// The description a client sends in ApplicationComm::Setup: every kind round
// trips, the server's functions are matched by structure and sizes, and the
// reader refuses what it does not know.
//
// The kinds are registered by RegisterBuiltinKinds (from the CouplerComm
// constructor and from Rebuild), which calls each kind file's registration
// function: a program that links the coupler links every kind's object file,
// even from static libraries, so no separate program without the kinds'
// factories is needed.
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "description.hpp"
#include "pcms/configuration.hpp"
#include "embedding_test_utils.hpp"
#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/field/embedding.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/geometry/quadrature.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#include <pcms/utility/coordinate_systems/parameter.hpp>
#include <cmath>
#include <map>
#include <string>
#include <vector>

using Catch::Matchers::ContainsSubstring;
using pcms::FunctionVariant;
using pcms::Real;

namespace
{

using Functions = std::vector<const FunctionVariant*>;

template <unsigned Dim>
std::shared_ptr<const pcms::Geometry> Grid(
  std::array<Real, Dim> bot_left, std::array<Real, Dim> edge_length,
  std::array<pcms::LO, Dim> divisions,
  std::shared_ptr<const pcms::CoordinateSystem> system)
{
  pcms::UniformGrid<Dim> grid{};
  for (unsigned d = 0; d < Dim; ++d) {
    grid.bot_left[d] = bot_left[d];
    grid.edge_length[d] = edge_length[d];
    grid.divisions[d] = divisions[d];
  }
  return pcms::uniform_grid::CreateGeometry(grid, std::move(system));
}

FunctionVariant Lagrange(std::shared_ptr<const pcms::Geometry> geometry,
                         std::string name, std::string layout, int order = 1,
                         int components = 1, bool identify_seams = true,
                         pcms::ValueBasis basis = {})
{
  return pcms::CreateLagrangeSpace(
           std::move(geometry), order, components,
           {.layout_name = std::move(layout), .identify_seams = identify_seams})
    ->CreateFunction<Real>(std::move(name), std::move(basis));
}

const pcms::Function<Real>& Get(const FunctionVariant& function)
{
  return std::get<pcms::Function<Real>>(function);
}

std::size_t Count(const std::string& text, const std::string& what)
{
  std::size_t n = 0;
  for (auto at = text.find(what); at != std::string::npos;
       at = text.find(what, at + 1)) {
    ++n;
  }
  return n;
}

/// `text` with `what` replaced by `with` at its first occurrence
std::string Replace(std::string text, const std::string& what,
                    const std::string& with)
{
  const auto at = text.find(what);
  REQUIRE(at != std::string::npos);
  return text.replace(at, what.size(), with);
}

std::map<std::string, FunctionVariant> Own(std::vector<FunctionVariant> all)
{
  std::map<std::string, FunctionVariant> own;
  for (auto& f : all) {
    auto name = std::visit([](const auto& g) { return g.GetName(); }, f);
    own.emplace(std::move(name), std::move(f));
  }
  return own;
}

std::vector<Real> HostValues(const pcms::Function<Real>& function)
{
  const auto values = function.GetDOFHolderDataHost().GetValues();
  std::vector<Real> result;
  for (std::size_t i = 0; i < values.extent(0); ++i) {
    for (std::size_t j = 0; j < values.extent(1); ++j) {
      result.push_back(values(i, j));
    }
  }
  return result;
}

Real SumOfWeights(const pcms::Quadrature& quadrature)
{
  const auto weights = Kokkos::create_mirror_view_and_copy(
    pcms::HostMemorySpace(), quadrature.weights);
  Real sum = 0;
  for (std::size_t i = 0; i < weights.extent(0); ++i) {
    sum += weights(i);
  }
  return sum;
}

/// A function on `space` in `basis` whose values at the DOF holders xi are
/// f(xi)
template <typename F>
std::shared_ptr<const pcms::Function<Real>> MakeFunction(
  const std::shared_ptr<const pcms::FunctionSpace>& space,
  pcms::ValueBasis basis, F f)
{
  auto function = std::make_shared<pcms::Function<Real>>(
    space->CreateFunction<Real>("data", std::move(basis)));
  const auto xi = pcms::test::CopyCoordinatesToHost(
    space->GetLayout()->GetDOFHolderCoordinates().GetValues());
  const auto n =
    static_cast<std::size_t>(space->GetLayout()->GetNumComponents());
  std::vector<Real> values(xi.extent(0) * n);
  for (std::size_t i = 0; i < xi.extent(0); ++i) {
    f(xi(i, 0), &values[i * n]);
  }
  function->SetDOFHolderDataHost(
    pcms::ValueView<const Real, pcms::HostMemorySpace>(
      function->GetData().GetValueBasis(),
      pcms::Rank2View<const Real, pcms::HostMemorySpace>(values.data(),
                                                         xi.extent(0), n)));
  return function;
}

/// An exchanged function on the annulus sector embedded in (R, Z), with a
/// given metric and volume or without
FunctionVariant EmbeddedFunction(bool given)
{
  using pcms::test::Annulus;
  const auto parameter = pcms::test::MakeUnitSquareGrid(4);
  const auto position = pcms::test::MakePositionFunction(
    pcms::CreateLagrangeSpace(parameter, 1, 2),
    [](const Real* xi, Real* x) {
      const auto image = Annulus::Position(xi[0], xi[1]);
      x[0] = image[0];
      x[1] = image[1];
    },
    pcms::csys::CreateCylindricalRZ());
  pcms::EmbeddingOptions options;
  if (given) {
    options.metric = MakeFunction(
      pcms::CreateLagrangeSpace(parameter, 1, 4),
      {.scaling = pcms::ComponentScaling::Natural,
       .variance = {pcms::Variance::Covariant, pcms::Variance::Covariant}},
      [](Real xi1, Real* g) {
        const Real rho = Annulus::Rho(xi1);
        g[0] = 0.25;
        g[1] = 0;
        g[2] = 0;
        g[3] = 4 * rho * rho;
      });
    options.volume =
      MakeFunction(pcms::CreateLagrangeSpace(parameter, 1, 1), {},
                   [](Real xi1, Real* j) { j[0] = Annulus::Rho(xi1); });
  }
  const auto embedded =
    pcms::CreateEmbeddedGeometry(parameter, position, std::move(options));
  return pcms::CreateEmbeddedSpace(
           embedded,
           pcms::CreateLagrangeSpace(parameter, 1, 1, {.layout_name = "emb"}))
    ->CreateFunction<Real>("P");
}

} // namespace

TEST_CASE("Each coordinate system kind round trips", "[coupler_description]")
{
  const std::vector<std::shared_ptr<const pcms::CoordinateSystem>> systems{
    pcms::csys::CreateCartesian(3, {{1, 2.0}}),
    pcms::csys::CreateCylindricalRThetaZ(0.5),
    pcms::csys::CreateCylindricalRZ(),
    pcms::csys::CreateParameterSystem("index", 3, {{1, 4.0}, {2, 8.0}})};
  for (const auto& system : systems) {
    CAPTURE(system->Kind());
    const auto geometry =
      system->Dimension() == 3
        ? Grid<3>({1.0, 0.0, 0.0}, {1.0, 0.5, 1.0}, {2, 2, 2}, system)
        : Grid<2>({1.0, 0.0}, {1.0, 1.0}, {2, 2}, system);
    auto function = Lagrange(geometry, "f", "grid");
    const auto description = pcms::detail::Describe(Functions{&function});
    const auto rebuilt = pcms::detail::Rebuild(description);
    REQUIRE(rebuilt.size() == 1);
    const auto& copy = Get(rebuilt[0]).GetSpace().GetCoordinateSystem();
    REQUIRE(copy->Kind() == system->Kind());
    REQUIRE(copy->Dimension() == system->Dimension());
    REQUIRE(
      std::vector(copy->PeriodicAxes().begin(), copy->PeriodicAxes().end()) ==
      std::vector(system->PeriodicAxes().begin(),
                  system->PeriodicAxes().end()));
    if (system->HasMetric()) {
      REQUIRE(*copy == *system);
    }
    std::vector<FunctionVariant> own;
    own.push_back(std::move(function));
    const auto own_map = Own(std::move(own));
    REQUIRE(pcms::detail::Match(description.text, own_map, true) ==
            std::vector<std::pair<std::string, bool>>{{"f", false}});
  }
}

TEST_CASE("Uniform grids and their Lagrange spaces round trip",
          "[coupler_description]")
{
  const auto periodic = pcms::csys::CreateCartesian(3, {{0, 1.0}});
  const std::vector<std::shared_ptr<const pcms::Geometry>> grids{
    Grid<1>({0.0}, {1.0}, {5}, pcms::csys::CreateCartesian(1, {{0, 1.0}})),
    Grid<2>({0.0, -1.0}, {1.0, 2.0}, {4, 3},
            pcms::csys::CreateCartesian(2, {{0, 1.0}})),
    Grid<3>({0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, {3, 2, 2}, periodic)};
  for (const auto& grid : grids) {
    for (const int order : {0, 1}) {
      for (const bool seams : {false, true}) {
        CAPTURE(grid->GetCoordinateSystem()->Dimension(), order, seams);
        auto function = Lagrange(grid, "f", "lagrange", order, 2, seams);
        const auto rebuilt =
          pcms::detail::Rebuild(pcms::detail::Describe(Functions{&function}));
        const auto& a = Get(function).GetLayout();
        const auto& b = Get(rebuilt[0]).GetLayout();
        REQUIRE(b.GetName() == "lagrange");
        REQUIRE(b.GetNumComponents() == 2);
        REQUIRE(b.GetNumDofHolder() == a.GetNumDofHolder());
        const auto ga = a.GetGidsHost();
        const auto gb = b.GetGidsHost();
        for (std::size_t i = 0; i < ga.extent(0); ++i) {
          REQUIRE(ga(i) == gb(i));
        }
      }
    }
  }
}

TEST_CASE("Embedded geometries and spaces round trip with their data",
          "[coupler_description]")
{
  const bool given = GENERATE(false, true);
  CAPTURE(given);
  auto function = EmbeddedFunction(given);
  const auto description = pcms::detail::Describe(Functions{&function});
  const auto rebuilt = pcms::detail::Rebuild(description);
  const auto original = std::dynamic_pointer_cast<const pcms::EmbeddedGeometry>(
    Get(function).GetSpace().GetGeometry());
  const auto copy = std::dynamic_pointer_cast<const pcms::EmbeddedGeometry>(
    Get(rebuilt[0]).GetSpace().GetGeometry());
  REQUIRE(copy != nullptr);
  REQUIRE(Get(rebuilt[0]).GetLayout().GetName() == "emb");
  REQUIRE(HostValues(*copy->GetPosition()) ==
          HostValues(*original->GetPosition()));
  REQUIRE((copy->GetMetric() != nullptr) == given);
  REQUIRE((copy->GetVolume() != nullptr) == given);
  if (given) {
    REQUIRE(HostValues(*copy->GetMetric()) ==
            HostValues(*original->GetMetric()));
    REQUIRE(HostValues(*copy->GetVolume()) ==
            HostValues(*original->GetVolume()));
  }
  REQUIRE(SumOfWeights(pcms::CreateGaussQuadrature(copy, 3)) ==
          SumOfWeights(pcms::CreateGaussQuadrature(original, 3)));
  std::vector<FunctionVariant> own;
  own.push_back(std::move(function));
  const auto own_map = Own(std::move(own));
  REQUIRE(pcms::detail::Match(description.text, own_map, true) ==
          std::vector<std::pair<std::string, bool>>{{"P", false}});
}

TEST_CASE("Value bases and duality round trip", "[coupler_description]")
{
  const auto grid =
    Grid<2>({0.0, 0.0}, {1.0, 1.0}, {2, 2}, pcms::csys::CreateCartesian(2));
  std::vector<FunctionVariant> functions;
  functions.push_back(Lagrange(grid, "scalar", "b1"));
  functions.push_back(Lagrange(grid, "odd_vector", "b2", 1, 2, true,
                               {.scaling = pcms::ComponentScaling::Physical,
                                .variance = pcms::values::Vector,
                                .parity = pcms::Parity::Odd}));
  functions.push_back(Lagrange(grid, "covector", "b2", 1, 2, true,
                               {.scaling = pcms::ComponentScaling::Natural,
                                .variance = pcms::values::Covector}));
  functions.push_back(Lagrange(
    grid, "mixed", "b4", 1, 4, true,
    {.scaling = pcms::ComponentScaling::Natural,
     .variance = {pcms::Variance::Contravariant, pcms::Variance::Covariant}}));
  functions.push_back(
    Lagrange(grid, "point", "b2", 1, 2, true,
             pcms::ValueBasis::Coordinates(pcms::csys::CreateCylindricalRZ())));
  functions.push_back(
    pcms::CreateLagrangeSpace(grid, 0, 1, {.layout_name = "b0"})
      ->CreateFunction<Real>({.name = "dual", .duality = pcms::Duality::Dual}));
  functions.push_back(Lagrange(grid, "with_units", "b1", 1, 1, true,
                               {.units = pcms::Units::Parse("m^-3")}));
  Functions pointers;
  for (const auto& f : functions) {
    pointers.push_back(&f);
  }
  const auto rebuilt = pcms::detail::Rebuild(pcms::detail::Describe(pointers));
  REQUIRE(rebuilt.size() == functions.size());
  for (std::size_t i = 0; i < functions.size(); ++i) {
    const auto& a = Get(functions[i]);
    const auto& b = Get(rebuilt[i]);
    CAPTURE(a.GetName());
    const auto& x = a.GetData().GetValueBasis();
    const auto& y = b.GetData().GetValueBasis();
    REQUIRE(b.GetName() == a.GetName());
    REQUIRE(b.GetMetadata().duality == a.GetMetadata().duality);
    REQUIRE(y == x);
    REQUIRE(y.kind == x.kind);
    REQUIRE(y.scaling == x.scaling);
    REQUIRE(y.variance == x.variance);
    REQUIRE(y.parity == x.parity);
    REQUIRE(y.units.has_value() == x.units.has_value());
    if (x.units && y.units) {
      REQUIRE(y.units->ToString() == x.units->ToString());
    }
    REQUIRE(pcms::detail::SameCoordinateSystem(y.system, x.system));
  }
}

TEST_CASE("A description names each object once", "[coupler_description]")
{
  const auto grid =
    Grid<2>({0.0, 0.0}, {1.0, 1.0}, {2, 2}, pcms::csys::CreateCartesian(2));
  const auto space =
    pcms::CreateLagrangeSpace(grid, 1, 1, {.layout_name = "s"});
  FunctionVariant a = space->CreateFunction<Real>("a");
  FunctionVariant b = space->CreateFunction<Real>("b");
  const auto description = pcms::detail::Describe(Functions{&a, &b});
  REQUIRE(Count(description.text, "\"lagrange\"") == 1);
  REQUIRE(Count(description.text, "\"uniform_grid\"") == 1);
  // the grid's system is also the system of both bases
  REQUIRE(Count(description.text, "\"cartesian\"") == 1);
  const auto rebuilt = pcms::detail::Rebuild(description);
  REQUIRE(Get(rebuilt[0]).GetSpacePtr() == Get(rebuilt[1]).GetSpacePtr());
}

TEST_CASE("The reader refuses unknown keys and schema versions",
          "[coupler_description]")
{
  const auto grid =
    Grid<2>({0.0, 0.0}, {1.0, 1.0}, {2, 2}, pcms::csys::CreateCartesian(2));
  auto function = Lagrange(grid, "f", "grid");
  const auto description = pcms::detail::Describe(Functions{&function});
  const auto rebuild = [](std::string text) {
    return pcms::detail::Rebuild({std::move(text), {}});
  };
  REQUIRE(rebuild(description.text).size() == 1);

  SECTION("unknown keys")
  {
    REQUIRE_THROWS_WITH(
      rebuild(Replace(description.text, "{", "{\"bogus\":1,")),
      ContainsSubstring("unknown key 'bogus' in the root"));
    REQUIRE_THROWS_WITH(
      rebuild(Replace(description.text, "\"kind\":\"uniform_grid\"",
                      "\"bogus\":1,\"kind\":\"uniform_grid\"")),
      ContainsSubstring("unknown key 'bogus' in geometries.g"));
    REQUIRE(rebuild(Replace(description.text, "\"extra\":{",
                            "\"extra\":{\"bogus\":1,"))
              .size() == 1);
  }
  SECTION("another schema version")
  {
    REQUIRE_THROWS_WITH(
      rebuild(Replace(description.text, "\"pcms_description\":1",
                      "\"pcms_description\":2")),
      ContainsSubstring("pcms_description must be 1"));
  }
}

TEST_CASE("The reader refuses unknown kinds and versions of nodes",
          "[coupler_description]")
{
  const auto grid =
    Grid<2>({0.0, 0.0}, {1.0, 1.0}, {2, 2}, pcms::csys::CreateCartesian(2));
  auto function = Lagrange(grid, "f", "grid");
  const auto text = pcms::detail::Describe(Functions{&function}).text;
  auto newer = text;
  const auto at = newer.find("\"version\":1", newer.find("\"uniform_grid\""));
  newer.replace(at, 11, "\"version\":2");
  REQUIRE_THROWS_WITH(pcms::detail::Rebuild({newer, {}}),
                      ContainsSubstring("'uniform_grid' of version 2"));
  REQUIRE_THROWS_WITH(
    pcms::detail::Rebuild(
      {Replace(text, "\"uniform_grid\"", "\"curvilinear_grid\""), {}}),
    ContainsSubstring("'curvilinear_grid' of version 1"));
}

TEST_CASE("The values of the geometry's functions must tile the block",
          "[coupler_description]")
{
  auto function = EmbeddedFunction(true);
  const auto description = pcms::detail::Describe(Functions{&function});
  REQUIRE(pcms::detail::Rebuild(description).size() == 1);
  SECTION("a block of another size")
  {
    auto values = description.values;
    values.pop_back();
    REQUIRE_THROWS_WITH(pcms::detail::Rebuild({description.text, values}),
                        ContainsSubstring("heavy must be float64"));
  }
  SECTION("a slice that does not start where the previous one ends")
  {
    REQUIRE_THROWS_WITH(
      pcms::detail::Rebuild(
        {Replace(description.text, "\"offset\":0", "\"offset\":1"),
         description.values}),
      ContainsSubstring("do not tile the block"));
  }
  SECTION("a shape that is not the space's")
  {
    REQUIRE_THROWS(pcms::detail::Rebuild(
      {Replace(description.text, "\"shape\":[25,", "\"shape\":[5,"),
       description.values}));
  }
}

TEST_CASE("Spaces no kind describes are described by their layout",
          "[coupler_description]")
{
  // an embedded geometry over a spline position (a mapped space creates no
  // functions)
  const auto parameter = pcms::test::MakeUnitSquareGrid(4);
  const auto embedded = pcms::CreateEmbeddedGeometry(
    parameter,
    pcms::test::MakeSplinePosition(parameter, pcms::test::Annulus::Position));
  FunctionVariant spline_embedded =
    pcms::CreateEmbeddedSpace(
      embedded,
      pcms::CreateLagrangeSpace(parameter, 1, 1, {.layout_name = "emb"}))
      ->CreateFunction<Real>("P");
  const auto description = pcms::detail::Describe(Functions{&spline_embedded});
  REQUIRE(Count(description.text, "\"layout\"") == 1);
  REQUIRE(description.values.empty());
  REQUIRE_THROWS_WITH(pcms::detail::Rebuild(description),
                      ContainsSubstring("was not described"));
  REQUIRE_THROWS_WITH(pcms::detail::Match(description.text, {}, true),
                      ContainsSubstring("cannot be described"));
  std::vector<FunctionVariant> own;
  own.push_back(std::move(spline_embedded));
  const auto own_map = Own(std::move(own));
  REQUIRE(pcms::detail::Match(description.text, own_map, true) ==
          std::vector<std::pair<std::string, bool>>{{"P", false}});
}

TEST_CASE("An exchanged function needs a layout name", "[coupler_description]")
{
  const auto grid =
    Grid<2>({0.0, 0.0}, {1.0, 1.0}, {2, 2}, pcms::csys::CreateCartesian(2));
  auto function = Lagrange(grid, "f", "");
  REQUIRE_THROWS_WITH(pcms::detail::Describe(Functions{&function}),
                      ContainsSubstring("has no name"));
}

TEST_CASE("The server's functions must be the client's",
          "[coupler_description]")
{
  const auto index = [] {
    return pcms::csys::CreateParameterSystem("index", 2, {{1, 4.0}});
  };
  const auto make = [&](pcms::LO ny) {
    return Lagrange(Grid<2>({0.0, 0.0}, {2.0, 4.0}, {2, ny}, index()), "P",
                    "bout_p");
  };
  auto client = make(4);
  const auto text = pcms::detail::Describe(Functions{&client}).text;

  SECTION("the same construction on the server")
  {
    std::vector<FunctionVariant> own;
    own.push_back(make(4));
    const auto own_map = Own(std::move(own));
    REQUIRE(pcms::detail::Match(text, own_map, true) ==
            std::vector<std::pair<std::string, bool>>{{"P", false}});
  }
  SECTION("another number of divisions")
  {
    std::vector<FunctionVariant> own;
    own.push_back(make(2));
    const auto own_map = Own(std::move(own));
    REQUIRE_THROWS_WITH(pcms::detail::Match(text, own_map, true),
                        ContainsSubstring("at P.space.geometry.divisions"));
  }
  SECTION("a function the server lacks is rebuilt")
  {
    REQUIRE(pcms::detail::Match(text, {}, true) ==
            std::vector<std::pair<std::string, bool>>{{"P", true}});
  }
}

TEST_CASE("The server's functions have the client's units",
          "[coupler_description]")
{
  const auto make = [](const char* units) {
    pcms::ValueBasis basis;
    if (units != nullptr) {
      basis.units = pcms::Units::Parse(units);
    }
    return Lagrange(Grid<1>({0.0}, {1.0}, {4}, pcms::csys::CreateCartesian(1)),
                    "T", "t", 1, 1, true, basis);
  };
  const auto match = [&](const char* client_units, const char* server_units) {
    auto client = make(client_units);
    std::vector<FunctionVariant> own;
    own.push_back(make(server_units));
    return pcms::detail::Match(pcms::detail::Describe(Functions{&client}).text,
                               Own(std::move(own)), true);
  };
  REQUIRE_NOTHROW(match("eV", "eV"));
  REQUIRE_NOTHROW(match("eV", nullptr));
  REQUIRE_NOTHROW(match(nullptr, "eV"));
#ifdef PCMS_ENABLE_UNITS
  REQUIRE_NOTHROW(match("T", "kg/(A*s^2)"));
  REQUIRE_THROWS_WITH(match("eV", "J"),
                      ContainsSubstring("at T.basis.units") &&
                        ContainsSubstring("differ in scale or offset"));
  REQUIRE_THROWS_WITH(match("eV", "m"),
                      ContainsSubstring("different dimensions"));
#else
  REQUIRE_NOTHROW(match("eV", "m"));
#endif
}
