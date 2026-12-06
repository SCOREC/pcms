#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <Kokkos_Core.hpp>
#include <Omega_h_library.hpp>
#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/coordinate_map.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#include <pcms/field/function_space.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/geometry/geometry.hpp>
#include <pcms/transfer/interpolator.hpp>
#include "field_test_utils.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using pcms::LO;
using pcms::Real;
using pcms::ValueBasis;

// An evaluation-only source on a geometry of its own: an analytic function
// whose component c at (R, theta, Z) is 2R + 3 theta - Z + c.
namespace
{

KOKKOS_INLINE_FUNCTION Real Value(Real r, Real theta, Real z, int c)
{
  return 2.0 * r + 3.0 * theta - z + c;
}

pcms::Function<Real> CreateSource(int num_components)
{
  return pcms::CreateAnalyticFunction(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x, const pcms::AnalyticValue& v) {
      for (size_t c = 0; c < v.extent(0); ++c) {
        v(c) = Value(x(0), x(1), x(2), static_cast<int>(c));
      }
    },
    pcms::csys::CreateCylindricalRThetaZ(), {}, num_components);
}

std::shared_ptr<const pcms::FunctionSpace> MakePoloidalTarget(
  Omega_h::Mesh& mesh, int num_components)
{
  return pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(mesh, pcms::csys::CreateCylindricalRZ()), 1,
    num_components,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
}

} // namespace

TEST_CASE("Evaluation-only space interpolates onto a poloidal plane")
{
  auto lib = Omega_h::Library{};
  auto mesh = pcms::test::BuildUnitSquare(lib, 1);
  const int num_components = GENERATE(1, 2);
  const auto f = CreateSource(num_components);
  const auto source = f.GetSpacePtr();
  auto target = MakePoloidalTarget(mesh, num_components);
  const Real theta0 = -0.3;
  const auto plane = pcms::CreateCoordinateEmbedding(
    pcms::csys::CreateCylindricalRZ(), pcms::csys::CreateCylindricalRThetaZ(),
    1, theta0);
  const auto interpolator = pcms::CreateInterpolator<Real>(
    pcms::CreateMappedSpace(source, plane), target);

  auto g = target->CreateFunction<Real>("g");
  interpolator->Apply(f, g);

  const auto coords = pcms::test::CopyCoordinatesToHost(
    target->GetLayout()->GetDOFHolderCoordinates().GetValues());
  const auto result = g.GetDOFHolderDataHost().GetValues();
  for (size_t i = 0; i < coords.extent(0); ++i) {
    for (int c = 0; c < num_components; ++c) {
      CAPTURE(i, c);
      REQUIRE_THAT(result(i, c),
                   WithinAbs(Value(coords(i, 0), theta0, coords(i, 1), c),
                             pcms::test::ExactTol));
    }
  }

  // Vectors would need the inverse of the embedding's 2 x 3 Jacobian.
  const ValueBasis vector{pcms::csys::CreateCylindricalRThetaZ(),
                          pcms::ComponentScaling::Physical,
                          pcms::values::Vector};
  const auto on_plane =
    pcms::CreateMappedSpace(source, plane)
      ->GetGeometry()
      ->Bind(target->GetLayout()->GetDOFHolderCoordinates());
  const auto evaluator = source->CreatePointEvaluator<Real>(on_plane);
  REQUIRE_THROWS_WITH(pcms::detail::PlanConversion(
                        *on_plane, vector, evaluator->OutputBasis(vector)),
                      ContainsSubstring("not square"));
}

TEST_CASE("FunctionSpace requires the geometry of its evaluator source")
{
  const auto layout =
    pcms::CreateEmptyLayout(pcms::csys::CreateCylindricalRThetaZ(), 1);
  const auto evaluator = CreateSource(1).GetSpacePtr();
  REQUIRE_THROWS_WITH(pcms::FunctionSpace(layout, evaluator, nullptr),
                      ContainsSubstring("the geometry must not be null"));
  REQUIRE_THROWS_WITH(pcms::FunctionSpace(layout, nullptr, nullptr),
                      ContainsSubstring("the geometry must not be null"));
  REQUIRE_THROWS_WITH(
    pcms::FunctionSpace(layout, evaluator,
                        CreateSource(1).GetSpace().GetGeometry()),
    ContainsSubstring("the evaluator source's geometry"));
}
