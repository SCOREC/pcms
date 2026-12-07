#include <catch2/catch_test_macros.hpp>
#include <pcms/configuration.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_mesh.hpp>
#include <pcms/backends/omega_h/omega_h.hpp>
#include <stdexcept>

#include "pcms/field/function_spaces.hpp"
#include "pcms/backends/uniform_grid/geometry.hpp"
#include <pcms/backends/point_cloud/geometry.hpp>
#include "pcms/field/field_data.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/field/out_of_bounds_policy.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/coordinate_view.hpp"
#include "pcms/utility/arrays.hpp"
#include "field_test_utils.hpp"
#include "pcms/utility/coordinate_systems/cartesian.hpp"

namespace pcms
{
using omega_h::CreateGeometry;
} // namespace pcms

using pcms::CoordinateSystem;
using pcms::Real;

namespace
{

// Evaluate checks the output's shape and tag before evaluating, the same way
// for every evaluator. `field` must be scalar.
void CheckOutputValidation(const pcms::PointEvaluator<Real>& evaluator,
                           const pcms::Field<Real>& field, int num_points)
{
  using OutView = Kokkos::View<Real**, pcms::DeviceMemorySpace>;
  REQUIRE(evaluator.NumPoints() == num_points);
  REQUIRE(field.GetLayout().GetNumComponents() == 1);
  auto scalar = [](OutView v) {
    return pcms::ValueView<Real, pcms::DeviceMemorySpace>(
      pcms::ValueBasis{}, pcms::MakeRank2View(v));
  };
  const auto n = static_cast<size_t>(num_points);

  REQUIRE_NOTHROW(evaluator.Evaluate(field, scalar(OutView("ok", n, 1))));
  REQUIRE_THROWS_AS(
    evaluator.Evaluate(field, scalar(OutView("short", n - 1, 1))),
    std::invalid_argument);
  REQUIRE_THROWS_AS(
    evaluator.Evaluate(field, scalar(OutView("long", n + 1, 1))),
    std::invalid_argument);
  REQUIRE_THROWS_AS(evaluator.Evaluate(field, scalar(OutView("wide", n, 2))),
                    std::invalid_argument);
  // One component is also a valid 1D vector, so only the tag is wrong.
  OutView out("tagged", n, 1);
  REQUIRE_THROWS_AS(
    evaluator.Evaluate(field,
                       pcms::ValueView<Real, pcms::DeviceMemorySpace>(
                         pcms::ValueBasis{pcms::csys::CreateCartesian(1),
                                          pcms::ComponentScaling::Physical,
                                          pcms::values::Vector},
                         pcms::MakeRank2View(out))),
    pcms::pcms_error);
}

// Two points inside [0,1]^2 and two outside.
const std::vector<Real> kMixedPoints = {0.25, 0.25, -0.5, 0.5,
                                        0.7,  0.3,  1.5,  0.5};

std::unique_ptr<pcms::PointEvaluator<Real>> CreateFillEvaluator(
  const pcms::FunctionSpace& space)
{
  return space.CreatePointEvaluator<Real>(pcms::test::Bind(
    *space.GetGeometry(), kMixedPoints,
    pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL, -1.0}));
}

} // namespace

TEST_CASE("PointEvaluator::Evaluate checks the output for every evaluator")
{
  auto lib = Omega_h::Library{};
  const int n = static_cast<int>(kMixedPoints.size()) / 2;
  pcms::UniformGrid<2> grid;
  grid.bot_left = {0.0, 0.0};
  grid.edge_length = {1.0, 1.0};
  grid.divisions = {10, 10};

  SECTION("Omega_h Lagrange")
  {
    auto mesh = Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 10,
                                   10, 0, false);
    auto space = pcms::CreateLagrangeSpace(
      pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian()), 1, 1,
      pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
    CheckOutputValidation(*CreateFillEvaluator(*space),
                          space->CreateFunction<Real>(), n);
  }
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
  SECTION("MeshFields Lagrange")
  {
    auto mesh = Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 10,
                                   10, 0, false);
    auto space = pcms::CreateLagrangeSpace(
      pcms::omega_h::CreateGeometry(mesh, pcms::detail::DeferredCartesian()), 1,
      1, pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::MeshFields});
    CheckOutputValidation(*CreateFillEvaluator(*space),
                          space->CreateFunction<Real>(), n);
  }
#endif
  SECTION("uniform grid Lagrange")
  {
    auto space =
      pcms::CreateLagrangeSpace(pcms::uniform_grid::CreateGeometry(
                                  grid, pcms::detail::DeferredCartesian()),
                                1, 1);
    CheckOutputValidation(*CreateFillEvaluator(*space),
                          space->CreateFunction<Real>(), n);
  }
  SECTION("uniform grid spline")
  {
    auto space = pcms::CreateSplineSpace(pcms::uniform_grid::CreateGeometry(
      grid, pcms::detail::DeferredCartesian()));
    CheckOutputValidation(*CreateFillEvaluator(*space),
                          space->CreateFunction<Real>(), n);
  }
#ifdef PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION
  SECTION("MLS point cloud")
  {
    std::vector<Real> sources;
    for (int j = 0; j < 5; ++j) {
      for (int i = 0; i < 5; ++i) {
        sources.push_back(0.25 * i);
        sources.push_back(0.25 * j);
      }
    }
    auto space = pcms::CreatePolynomialReconstructionSpace(
      pcms::point_cloud::CreateGeometry(
        pcms::CoordinateView<pcms::HostMemorySpace>(
          pcms::detail::DeferredCartesian(),
          pcms::Rank2View<const Real, pcms::HostMemorySpace>(sources.data(), 25,
                                                             2))));
    const auto pts = pcms::test::StandardEvalCoords2D();
    auto evaluator = space->CreatePointEvaluator<Real>(
      pcms::test::Bind(*space->GetGeometry(), pts));
    CheckOutputValidation(*evaluator, space->CreateFunction<Real>(),
                          static_cast<int>(pts.size()) / 2);
  }
#endif
}

// ============================================================================
// OmegaH order-1 — basic evaluation via new API
// ============================================================================

TEST_CASE("PointEvaluator: OmegaH order-1 linear evaluation")
{
  auto lib = Omega_h::Library{};
  auto mesh = Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 100,
                                 100, 0, false);

  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});

  auto field_data = factory->CreateFunction<Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return pcms::test::linear_f(x(0), x(1));
                      },
                      field_data),
                    field_data);

  auto pts = pcms::test::StandardEvalCoords2D();
  int n = static_cast<int>(pts.size()) / 2;
  auto evaluator = factory->CreatePointEvaluator<Real>(
    pcms::test::Bind(*factory->GetGeometry(), pts));
  pcms::test::CheckEvaluation(
    *evaluator, field_data, pts,
    OMEGA_H_LAMBDA(Real x, Real y) { return pcms::test::linear_f(x, y); });
}

// ============================================================================
// OmegaH order-1 — repeated evaluation: same PointEvaluator, two FieldDatas
// ============================================================================

TEST_CASE("PointEvaluator: same evaluator reused for two FieldData objects")
{
  auto lib = Omega_h::Library{};
  auto mesh =
    Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 50, 50, 0, false);

  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});

  auto field_a = factory->CreateFunction<Real>();
  auto field_b = factory->CreateFunction<Real>();

  // field_a: linear_f;  field_b: constant 42
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return pcms::test::linear_f(x(0), x(1));
                      },
                      field_a),
                    field_a);
  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return Real(42); },
      field_b),
    field_b);

  auto pts = pcms::test::StandardEvalCoords2D();

  // Create the PointEvaluator once and reuse it for both fields.
  auto evaluator = factory->CreatePointEvaluator<Real>(
    pcms::test::Bind(*factory->GetGeometry(), pts));

  pcms::test::CheckEvaluation(
    *evaluator, field_a, pts,
    OMEGA_H_LAMBDA(Real x, Real y) { return pcms::test::linear_f(x, y); });
  pcms::test::CheckEvaluation(
    *evaluator, field_b, pts, OMEGA_H_LAMBDA(Real, Real) { return Real(42); });
}

// ============================================================================
// OmegaH order-1 — OutOfBoundsPolicy::FILL
// ============================================================================

TEST_CASE("PointEvaluator: OmegaH order-1 out-of-bounds fill")
{
  auto lib = Omega_h::Library{};
  auto mesh =
    Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 20, 20, 0, false);

  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});

  auto field_data = factory->CreateFunction<Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return pcms::test::linear_f(x(0), x(1));
                      },
                      field_data),
                    field_data);

  // Points clearly outside [0,1]^2
  const auto outside_pts = pcms::test::StandardOutsideCoords2D();
  pcms::OutOfBoundsPolicy policy{pcms::OutOfBoundsMode::FILL, -999.0};
  auto evaluator = factory->CreatePointEvaluator<Real>(
    pcms::test::Bind(*factory->GetGeometry(), outside_pts, policy));
  pcms::test::CheckFillMode(*evaluator, field_data, -999.0, outside_pts);
}

// ============================================================================
// UniformGrid — basic evaluation via new API
// ============================================================================

TEST_CASE("PointEvaluator: UniformGrid order-1 linear evaluation")
{
  // 2D grid: [0,1]^2 with 10x10 divisions
  const int N = 10;
  pcms::UniformGrid<2> grid;
  grid.bot_left = {0.0, 0.0};
  grid.edge_length = {1.0, 1.0};
  grid.divisions = {N, N};

  auto factory = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(grid, pcms::detail::DeferredCartesian()),
    1, 1);

  auto field_data = factory->CreateFunction<Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return pcms::test::linear_f(x(0), x(1));
                      },
                      field_data),
                    field_data);
  auto pts = pcms::test::StandardEvalCoords2D();
  int n = static_cast<int>(pts.size()) / 2;
  auto evaluator = factory->CreatePointEvaluator<Real>(
    pcms::test::Bind(*factory->GetGeometry(), pts));
  pcms::test::CheckEvaluation(
    *evaluator, field_data, pts,
    OMEGA_H_LAMBDA(Real x, Real y) { return pcms::test::linear_f(x, y); },
    1e-8);
}

TEST_CASE("PointEvaluator: SplineFunctionSpace uniform-grid evaluation")
{
  const int N = 10;
  pcms::UniformGrid<2> grid;
  grid.bot_left = {0.0, 0.0};
  grid.edge_length = {1.0, 1.0};
  grid.divisions = {N, N};

  auto factory = pcms::CreateSplineSpace(pcms::uniform_grid::CreateGeometry(
    grid, pcms::detail::DeferredCartesian()));

  auto field_data = factory->CreateFunction<Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return pcms::test::linear_f(x(0), x(1));
                      },
                      field_data),
                    field_data);
  auto pts = pcms::test::StandardEvalCoords2D();
  int n = static_cast<int>(pts.size()) / 2;
  auto evaluator = factory->CreatePointEvaluator<Real>(
    pcms::test::Bind(*factory->GetGeometry(), pts));
  pcms::test::CheckEvaluation(
    *evaluator, field_data, pts,
    OMEGA_H_LAMBDA(Real x, Real y) { return pcms::test::linear_f(x, y); },
    1e-8);
}

TEST_CASE("PointEvaluator: uniform grids report the points they fill")
{
  pcms::UniformGrid<2> grid;
  grid.bot_left = {0.0, 0.0};
  grid.edge_length = {1.0, 1.0};
  grid.divisions = {10, 10};
  const std::vector<Real> pts = {0.25, 0.25, -0.5, 0.5, 0.7, 0.3, 1.5, 0.5};
  const std::vector<bool> is_inside = {true, false, true, false};
  auto linear = OMEGA_H_LAMBDA(Real x, Real y)
  {
    return pcms::test::linear_f(x, y);
  };

  SECTION("Lagrange")
  {
    auto factory =
      pcms::CreateLagrangeSpace(pcms::uniform_grid::CreateGeometry(
                                  grid, pcms::detail::DeferredCartesian()),
                                1, 1);
    auto field = factory->CreateFunction<Real>();
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                          return linear(x(0), x(1));
                        },
                        field),
                      field);
    pcms::test::CheckEvaluationWithFill(factory, field, pts, is_inside, linear,
                                        -999.0, 1e-8);
  }
  SECTION("spline")
  {
    auto factory = pcms::CreateSplineSpace(pcms::uniform_grid::CreateGeometry(
      grid, pcms::detail::DeferredCartesian()));
    auto field = factory->CreateFunction<Real>();
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                          return linear(x(0), x(1));
                        },
                        field),
                      field);
    pcms::test::CheckEvaluationWithFill(factory, field, pts, is_inside, linear,
                                        -999.0, 1e-8);
  }
  SECTION("no fill without the FILL policy")
  {
    auto factory =
      pcms::CreateLagrangeSpace(pcms::uniform_grid::CreateGeometry(
                                  grid, pcms::detail::DeferredCartesian()),
                                1, 1);
    auto evaluator = factory->CreatePointEvaluator<Real>(pcms::test::Bind(
      *factory->GetGeometry(), pts,
      pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::NEAREST_BOUNDARY}));
    REQUIRE(evaluator->FilledPoints().extent(0) == 0);
  }
}

// ============================================================================
// FieldLayout — metadata interface
// ============================================================================

TEST_CASE("FieldLayout: metadata queries")
{
  auto lib = Omega_h::Library{};
  auto mesh =
    Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 10, 10, 0, false);

  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
  auto layout = factory->GetLayout();

  auto coords = layout->GetDOFHolderCoordinates();
  REQUIRE(pcms::detail::SameCoordinateSystem(coords.GetCoordinateSystem(),
                                             pcms::csys::CreateCartesian(2)));
  REQUIRE(coords.GetValues().extent(0) > 0);
  REQUIRE(coords.GetValues().extent(1) == 2);
}

// ============================================================================
// FieldData / FieldLayout metadata queries
// ============================================================================

TEST_CASE("FieldData: layout metadata queries")
{
  auto lib = Omega_h::Library{};
  auto mesh =
    Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 10, 10, 0, false);

  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
  auto field_data = factory->CreateFunction<Real>();

  auto coords = factory->GetLayout()->GetDOFHolderCoordinates();
  REQUIRE(pcms::detail::SameCoordinateSystem(coords.GetCoordinateSystem(),
                                             pcms::csys::CreateCartesian(2)));
  REQUIRE(coords.GetValues().extent(0) > 0);
  REQUIRE(coords.GetValues().extent(1) == 2);
}

// ============================================================================
// CreateFieldData / SimpleFieldData round-trip
// ============================================================================

TEST_CASE("SimpleFieldData: set and get DOF holder data round-trip")
{
  auto lib = Omega_h::Library{};
  auto mesh =
    Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 10, 10, 0, false);

  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
  auto field_data = factory->CreateFunction<Real>();

  auto& layout = *factory->GetLayout();
  int n = layout.GetNumDofHolder();
  REQUIRE(n > 0);

  // Write sequential values
  std::vector<Real> data_in(n);
  for (int i = 0; i < n; ++i)
    data_in[i] = static_cast<Real>(i) * 0.5;

  field_data.SetDOFHolderDataHost(
    pcms::ValueView<const pcms::Real, pcms::HostMemorySpace>(
      pcms::ValueBasis{}, pcms::Rank2View<const Real, pcms::HostMemorySpace>(
                            data_in.data(), n, 1)));

  auto data_out = pcms::detail::FlattenToRank1View(
    field_data.GetDOFHolderDataHost().GetValues());
  REQUIRE(static_cast<int>(data_out.size()) == n);
  for (int i = 0; i < n; ++i) {
    REQUIRE(data_out[i] == Catch::Approx(data_in[i]));
  }
}

// ============================================================================
// MeshFields layout metadata (only when MeshFields is enabled)
// ============================================================================

#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
TEST_CASE("FieldLayout: MeshFields metadata queries")
{
  auto lib = Omega_h::Library{};
  auto mesh =
    Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 10, 10, 0, false);

  auto geometry =
    pcms::omega_h::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::MeshFields});

  auto layout = factory->GetLayout();
  auto coords = layout->GetDOFHolderCoordinates();
  REQUIRE(pcms::detail::SameCoordinateSystem(coords.GetCoordinateSystem(),
                                             pcms::csys::CreateCartesian(2)));
  REQUIRE(coords.GetValues().extent(0) > 0);
  REQUIRE(coords.GetValues().extent(1) == 2);
}

TEST_CASE("PointEvaluator: MeshFields order-1 linear evaluation")
{
  auto lib = Omega_h::Library{};
  auto mesh = Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 100,
                                 100, 0, false);

  auto geometry =
    pcms::omega_h::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::MeshFields});

  auto field_data = factory->CreateFunction<Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return pcms::test::linear_f(x(0), x(1));
                      },
                      field_data),
                    field_data);

  auto pts = pcms::test::StandardEvalCoords2D();
  int n = static_cast<int>(pts.size()) / 2;
  auto evaluator = factory->CreatePointEvaluator<Real>(
    pcms::test::Bind(*factory->GetGeometry(), pts));
  pcms::test::CheckEvaluation(
    *evaluator, field_data, pts,
    OMEGA_H_LAMBDA(Real x, Real y) { return pcms::test::linear_f(x, y); });
}

TEST_CASE("PointEvaluator: MeshFields out-of-bounds fill")
{
  auto lib = Omega_h::Library{};
  auto mesh =
    Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 20, 20, 0, false);

  auto geometry =
    pcms::omega_h::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::MeshFields});

  auto field_data = factory->CreateFunction<Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return pcms::test::linear_f(x(0), x(1));
                      },
                      field_data),
                    field_data);

  const auto outside_pts = pcms::test::StandardOutsideCoords2D();
  pcms::OutOfBoundsPolicy policy{pcms::OutOfBoundsMode::FILL, -999.0};
  auto evaluator = factory->CreatePointEvaluator<Real>(
    pcms::test::Bind(*factory->GetGeometry(), outside_pts, policy));
  pcms::test::CheckFillMode(*evaluator, field_data, -999.0, outside_pts);
}

TEST_CASE(
  "PointEvaluator: MeshFields same evaluator reused for two FieldData objects")
{
  auto lib = Omega_h::Library{};
  auto mesh =
    Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 50, 50, 0, false);

  auto geometry =
    pcms::omega_h::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::MeshFields});

  auto field_a = factory->CreateFunction<Real>();
  auto field_b = factory->CreateFunction<Real>();
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return pcms::test::linear_f(x(0), x(1));
                      },
                      field_a),
                    field_a);
  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return Real(42); },
      field_b),
    field_b);

  auto pts = pcms::test::StandardEvalCoords2D();

  // Create the PointEvaluator once and reuse it for both fields.
  auto evaluator = factory->CreatePointEvaluator<Real>(
    pcms::test::Bind(*factory->GetGeometry(), pts));

  pcms::test::CheckEvaluation(
    *evaluator, field_a, pts,
    OMEGA_H_LAMBDA(Real x, Real y) { return pcms::test::linear_f(x, y); });
  pcms::test::CheckEvaluation(
    *evaluator, field_b, pts, OMEGA_H_LAMBDA(Real, Real) { return Real(42); });
}

TEST_CASE("PointEvaluator: MeshFields order-1 multi-component (2) evaluation")
{
  auto lib = Omega_h::Library{};
  auto mesh =
    Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 50, 50, 0, false);

  auto geometry =
    pcms::omega_h::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 2,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::MeshFields});

  auto field = factory->CreateFunction<Real>();
  auto layout = factory->GetLayout();
  REQUIRE(layout->GetNumComponents() == 2);

  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                    const pcms::AnalyticValue& v) {
                        v(0) = x(0) + x(1);
                        v(1) = 2.0 * x(0) - x(1);
                      },
                      field),
                    field);

  auto pts = pcms::test::StandardEvalCoords2D();
  int n = static_cast<int>(pts.size()) / 2;
  auto evaluator = factory->CreatePointEvaluator<Real>(
    pcms::test::Bind(*factory->GetGeometry(), pts));

  Kokkos::View<Real**, pcms::DeviceMemorySpace> out("out", n, 2);
  evaluator->Evaluate(field, pcms::test::TagLike(field, out));
  auto out_host =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), out);

  for (int i = 0; i < n; ++i) {
    Real x = pts[2 * static_cast<size_t>(i)];
    Real y = pts[2 * static_cast<size_t>(i) + 1];
    INFO("Point " << i << " (" << x << ", " << y << ")");
    REQUIRE(out_host(i, 0) == Catch::Approx(x + y).margin(1e-8));
    REQUIRE(out_host(i, 1) == Catch::Approx(2.0 * x - y).margin(1e-8));
  }
}

TEST_CASE("PointEvaluator: MeshFields order-1 multi-component (3) evaluation")
{
  auto lib = Omega_h::Library{};
  auto mesh =
    Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 1, 1, 0, 50, 50, 0, false);

  auto geometry =
    pcms::omega_h::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(
    geometry, 1, 3,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::MeshFields});

  auto field = factory->CreateFunction<Real>();
  auto layout = factory->GetLayout();
  REQUIRE(layout->GetNumComponents() == 3);

  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                    const pcms::AnalyticValue& v) {
                        v(0) = x(0);
                        v(1) = x(1);
                        v(2) = x(0) * x(1);
                      },
                      field),
                    field);

  auto pts = pcms::test::StandardEvalCoords2D();
  int n = static_cast<int>(pts.size()) / 2;
  auto evaluator = factory->CreatePointEvaluator<Real>(
    pcms::test::Bind(*factory->GetGeometry(), pts));

  Kokkos::View<Real**, pcms::DeviceMemorySpace> out("out", n, 3);
  evaluator->Evaluate(field, pcms::test::TagLike(field, out));
  auto out_host =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), out);

  for (int i = 0; i < n; ++i) {
    Real x = pts[2 * static_cast<size_t>(i)];
    Real y = pts[2 * static_cast<size_t>(i) + 1];
    INFO("Point " << i << " (" << x << ", " << y << ")");
    REQUIRE(out_host(i, 0) == Catch::Approx(x).margin(1e-8));
    REQUIRE(out_host(i, 1) == Catch::Approx(y).margin(1e-8));
    REQUIRE(out_host(i, 2) == Catch::Approx(x * y).margin(1e-8));
  }
}
#endif // PCMS_ENABLE_OMEGA_H_MESHFIELDS
