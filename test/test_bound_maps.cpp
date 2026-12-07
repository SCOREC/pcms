#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <pcms/field/coordinate_map.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#include <pcms/utility/coordinate_systems/parameter.hpp>
#include <pcms/backends/omega_h/omega_h_geometry.hpp>
#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/transfer/interpolator.hpp>
#include "field_test_utils.hpp"
#include "pcms/field/point_rows.hpp"
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace pcms
{
using omega_h::CreateGeometry;
} // namespace pcms

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using pcms::ComponentScaling;
using pcms::CoordinateMap;
using pcms::DeviceMemorySpace;
using pcms::FunctionSpace;
using pcms::GO;
using pcms::HostMemorySpace;
using pcms::LagrangeBackend;
using pcms::LagrangeOptions;
using pcms::OutOfBoundsMode;
using pcms::OutOfBoundsPolicy;
using pcms::Real;
using pcms::ValueBasis;
using pcms::ValueView;
namespace values = pcms::values;

namespace
{

std::shared_ptr<const FunctionSpace> BuildCylindricalSource(
  Omega_h::Library& lib, Omega_h::Mesh& mesh, int num_components)
{
  mesh = Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, 2.0, 1.6, 1.1, 8, 8,
                            6, false);
  return CreateLagrangeSpace(
    pcms::CreateGeometry(mesh, pcms::csys::CreateCylindricalRThetaZ()), 1,
    num_components, LagrangeOptions{.backend = LagrangeBackend::OmegaH});
}

std::shared_ptr<const FunctionSpace> BuildCartesianTarget(Omega_h::Library& lib,
                                                          Omega_h::Mesh& mesh,
                                                          int num_components,
                                                          double x_extent = 1.0)
{
  mesh = Omega_h::build_box(lib.world(), OMEGA_H_SIMPLEX, x_extent, 1.0, 1.0, 4,
                            4, 4, false);
  return CreateLagrangeSpace(
    pcms::CreateGeometry(mesh, pcms::csys::CreateCartesian(3)), 1,
    num_components, LagrangeOptions{.backend = LagrangeBackend::OmegaH});
}

ValueBasis CylindricalVector()
{
  return ValueBasis{pcms::csys::CreateCylindricalRThetaZ(),
                    ComponentScaling::Physical, values::Vector};
}

ValueBasis CartesianVector()
{
  return ValueBasis{pcms::csys::CreateCartesian(3), ComponentScaling::Physical,
                    values::Vector};
}

std::shared_ptr<const CoordinateMap> CartToCyl()
{
  return pcms::CreateCartesianToCylindrical();
}

/// Binds the DOF holders of `target` on the geometry of `source` through
/// `map`, as an Interpolator across coordinate systems needs.
// Rotation by `alpha` about z, a map between Cartesian frames.
struct Rotation
{
  Real alpha;

  KOKKOS_FUNCTION void operator()(const Kokkos::Array<Real, 3>& x,
                                  Kokkos::Array<Real, 3>& out,
                                  Kokkos::Array<Real, 9>& jacobian) const
  {
    const Real c = Kokkos::cos(alpha);
    const Real s = Kokkos::sin(alpha);
    out[0] = c * x[0] - s * x[1];
    out[1] = s * x[0] + c * x[1];
    out[2] = x[2];
    jacobian = {c, -s, 0, s, c, 0, 0, 0, 1};
  }
};

// From a frame u rotated by alpha about z (x = R(alpha) u) to (R, theta, Z).
struct RotatedToCylindrical
{
  Real alpha;

  KOKKOS_FUNCTION void operator()(const Kokkos::Array<Real, 3>& u,
                                  Kokkos::Array<Real, 3>& out,
                                  Kokkos::Array<Real, 9>& jacobian) const
  {
    const Real r = Kokkos::sqrt(u[0] * u[0] + u[1] * u[1]);
    out[0] = r;
    out[1] = Kokkos::atan2(u[1], u[0]) + alpha;
    out[2] = u[2];
    jacobian = {u[0] / r, u[1] / r, 0, -u[1] / (r * r), u[0] / (r * r), 0,
                0,        0,        1};
  }
};

// Binds `coords` on the geometry of `space` seen through `map`.
std::shared_ptr<const pcms::BoundPoints> BindThrough(
  std::shared_ptr<const FunctionSpace> space,
  std::shared_ptr<const CoordinateMap> map,
  pcms::CoordinateView<DeviceMemorySpace> coords, OutOfBoundsPolicy policy = {})
{
  return pcms::CreateMappedSpace(std::move(space), std::move(map))
    ->GetGeometry()
    ->Bind(std::move(coords), policy);
}

} // namespace

TEST_CASE("Bind with a map: scalar evaluation maps the query points")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh src_mesh(&lib), tgt_mesh(&lib);
  auto src = BuildCylindricalSource(lib, src_mesh, 1);
  auto tgt = BuildCartesianTarget(lib, tgt_mesh, 1);
  auto f = src->CreateFunction<Real>("f");
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return 2.0 * x(0) + 3.0 * x(1) - x(2);
                      },
                      f),
                    f);

  const auto pts = tgt->GetLayout()->GetDOFHolderCoordinates();
  const int n = static_cast<int>(pts.GetValues().extent(0));
  const auto bound = BindThrough(src, CartToCyl(), pts, OutOfBoundsPolicy{});
  REQUIRE(&pcms::detail::LeafGeometry(*bound) == src->GetGeometry().get());
  REQUIRE(pcms::detail::Levels(*bound).size() == 1);
  REQUIRE(pcms::detail::SameCoordinateSystem(bound->GetCoordinateSystem(),
                                             tgt->GetCoordinateSystem()));
  REQUIRE(bound->NumPoints() == n);
  REQUIRE_THROWS_AS(bound->LocatedPoints(), pcms::pcms_error);
  auto evaluator = src->CreatePointEvaluator<Real>(bound);
  REQUIRE(evaluator->OutputBasis(ValueBasis{}) == ValueBasis{});

  const auto coords = pcms::test::CopyCoordinatesToHost(pts.GetValues());
  const auto located = pcms::test::CopyCoordinatesToHost(
    CartToCyl()->Bind(pts)->MappedPoints().GetValues());
  const auto result =
    pcms::test::EvaluateToHost(*evaluator, f, ValueBasis{}, 1);
  for (int i = 0; i < n; ++i) {
    const Real x = coords(i, 0), y = coords(i, 1), z = coords(i, 2);
    CAPTURE(i);
    REQUIRE_THAT(located(i, 0),
                 WithinAbs(std::sqrt(x * x + y * y), pcms::test::EvalTol));
    REQUIRE_THAT(located(i, 1),
                 WithinAbs(std::atan2(y, x), pcms::test::EvalTol));
    REQUIRE_THAT(result(i, 0), WithinAbs(2.0 * std::sqrt(x * x + y * y) +
                                           3.0 * std::atan2(y, x) - z,
                                         pcms::test::EvalTol));
  }
}

TEST_CASE("Bind with a map: vector evaluation rotates into the target basis")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh src_mesh(&lib), tgt_mesh(&lib);
  auto src = BuildCylindricalSource(lib, src_mesh, 3);
  auto tgt = BuildCartesianTarget(lib, tgt_mesh, 3);
  auto b = src->CreateFunction<Real>(
    "b", {.scaling = ComponentScaling::Physical, .variance = values::Vector});
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                    const pcms::AnalyticValue& v) {
                        v(0) = x(0);
                        v(1) = 0.0;
                        v(2) = x(2);
                      },
                      b),
                    b);

  const auto pts = tgt->GetLayout()->GetDOFHolderCoordinates();
  const int n = static_cast<int>(pts.GetValues().extent(0));
  auto evaluator = src->CreatePointEvaluator<Real>(
    BindThrough(src, CartToCyl(), pts, OutOfBoundsPolicy{}));
  REQUIRE(evaluator->OutputBasis(CylindricalVector()) == CartesianVector());
  REQUIRE(evaluator->OutputBasis(CartesianVector()) == CartesianVector());
  const ValueBasis natural_cylindrical{pcms::csys::CreateCylindricalRThetaZ(),
                                       ComponentScaling::Natural,
                                       values::Vector};
  // natural components are re-expressed too (the map's Jacobian), keeping
  // their scaling
  REQUIRE(evaluator->OutputBasis(natural_cylindrical) ==
          ValueBasis{pcms::csys::CreateCartesian(3), ComponentScaling::Natural,
                     values::Vector});
  // a basis of another system passes through
  const ValueBasis rz{pcms::csys::CreateCylindricalRZ(),
                      ComponentScaling::Physical, values::Vector};
  REQUIRE(evaluator->OutputBasis(rz) == rz);

  const auto coords = pcms::test::CopyCoordinatesToHost(pts.GetValues());
  const auto result =
    pcms::test::EvaluateToHost(*evaluator, b, CartesianVector(), 3);
  for (int i = 0; i < n; ++i) {
    CAPTURE(i);
    REQUIRE_THAT(result(i, 0), WithinAbs(coords(i, 0), pcms::test::EvalTol));
    REQUIRE_THAT(result(i, 1), WithinAbs(coords(i, 1), pcms::test::EvalTol));
    REQUIRE_THAT(result(i, 2), WithinAbs(coords(i, 2), pcms::test::EvalTol));
  }

  SECTION("evaluate gates the field's stored basis and the output tag")
  {
    auto natural = src->CreateFunction<Real>(
      "c", {.scaling = ComponentScaling::Natural, .variance = values::Vector});
    Kokkos::View<Real**, DeviceMemorySpace> out("out", n, 3);
    // natural components pass through the map's Jacobian, and stay natural
    REQUIRE_NOTHROW(evaluator->Evaluate(
      natural, ValueView<Real, DeviceMemorySpace>(
                 ValueBasis{pcms::csys::CreateCartesian(3),
                            ComponentScaling::Natural, values::Vector},
                 pcms::MakeRank2View(out))));
    REQUIRE_NOTHROW(evaluator->EvaluateInBasis(
      natural, ValueView<Real, DeviceMemorySpace>(CartesianVector(),
                                                  pcms::MakeRank2View(out))));
    REQUIRE_THROWS_WITH(
      evaluator->Evaluate(b, ValueView<Real, DeviceMemorySpace>(
                               CylindricalVector(), pcms::MakeRank2View(out))),
      ContainsSubstring("does not match"));
  }

  SECTION("evaluate rejects an output with the wrong number of points")
  {
    REQUIRE(evaluator->NumPoints() == n);
    Kokkos::View<Real**, DeviceMemorySpace> short_out("short_out", n - 1, 3);
    REQUIRE_THROWS_AS(evaluator->Evaluate(b, ValueView<Real, DeviceMemorySpace>(
                                               CartesianVector(),
                                               pcms::MakeRank2View(short_out))),
                      std::invalid_argument);
  }
}

TEST_CASE("Bind with a map: FILL rows survive the rotation untouched")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh src_mesh(&lib), tgt_mesh(&lib);
  auto src = BuildCylindricalSource(lib, src_mesh, 3);
  auto tgt = BuildCartesianTarget(lib, tgt_mesh, 3, 3.0);
  auto b = src->CreateFunction<Real>(
    "b", {.scaling = ComponentScaling::Physical, .variance = values::Vector});
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                    const pcms::AnalyticValue& v) {
                        v(0) = x(0);
                        v(1) = 0.0;
                        v(2) = x(2);
                      },
                      b),
                    b);

  const Real fill = -7.0;
  const auto pts = tgt->GetLayout()->GetDOFHolderCoordinates();
  const int n = static_cast<int>(pts.GetValues().extent(0));
  auto evaluator = src->CreatePointEvaluator<Real>(BindThrough(
    src, CartToCyl(), pts, OutOfBoundsPolicy{OutOfBoundsMode::FILL, fill}));

  const auto coords = pcms::test::CopyCoordinatesToHost(pts.GetValues());
  const auto result =
    pcms::test::EvaluateToHost(*evaluator, b, CartesianVector(), 3);
  int num_filled = 0;
  for (int i = 0; i < n; ++i) {
    const Real x = coords(i, 0), y = coords(i, 1);
    CAPTURE(i);
    if (std::sqrt(x * x + y * y) > 2.0) {
      ++num_filled;
      REQUIRE(result(i, 0) == fill);
      REQUIRE(result(i, 1) == fill);
      REQUIRE(result(i, 2) == fill);
    } else {
      REQUIRE_THAT(result(i, 0), WithinAbs(x, pcms::test::EvalTol));
      REQUIRE_THAT(result(i, 1), WithinAbs(y, pcms::test::EvalTol));
      REQUIRE_THAT(result(i, 2), WithinAbs(coords(i, 2), pcms::test::EvalTol));
    }
  }
  REQUIRE(num_filled > 0);
  REQUIRE(static_cast<int>(evaluator->FilledPoints().extent(0)) == num_filled);
}

TEST_CASE("Bind with a map: in-bounds values equal to the fill value are "
          "still rotated")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh src_mesh(&lib), tgt_mesh(&lib);
  auto src = BuildCylindricalSource(lib, src_mesh, 3);
  auto tgt = BuildCartesianTarget(lib, tgt_mesh, 3, 3.0);
  const Real fill = 1.0;
  auto b = src->CreateFunction<Real>(
    "b", {.scaling = ComponentScaling::Physical, .variance = values::Vector});
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/,
                                    const pcms::AnalyticValue& v) {
                        v(0) = fill;
                        v(1) = fill;
                        v(2) = fill;
                      },
                      b),
                    b);

  const auto pts = tgt->GetLayout()->GetDOFHolderCoordinates();
  const int n = static_cast<int>(pts.GetValues().extent(0));
  auto evaluator = src->CreatePointEvaluator<Real>(BindThrough(
    src, CartToCyl(), pts, OutOfBoundsPolicy{OutOfBoundsMode::FILL, fill}));

  const auto coords = pcms::test::CopyCoordinatesToHost(pts.GetValues());
  const auto result =
    pcms::test::EvaluateToHost(*evaluator, b, CartesianVector(), 3);
  int num_rotated = 0;
  for (int i = 0; i < n; ++i) {
    const Real x = coords(i, 0), y = coords(i, 1);
    const Real r = std::sqrt(x * x + y * y);
    CAPTURE(i);
    if (r > 2.0) {
      REQUIRE(result(i, 0) == fill);
      REQUIRE(result(i, 1) == fill);
    } else if (r > 0.0) {
      const Real c = x / r, s = y / r;
      REQUIRE_THAT(result(i, 0),
                   WithinAbs(fill * (c - s), pcms::test::EvalTol));
      REQUIRE_THAT(result(i, 1),
                   WithinAbs(fill * (s + c), pcms::test::EvalTol));
      ++num_rotated;
    }
    REQUIRE_THAT(result(i, 2), WithinAbs(fill, pcms::test::EvalTol));
  }
  REQUIRE(num_rotated > 0);
}

TEST_CASE("Bind with a map: the query points must be in the geometry's "
          "system")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh src_mesh(&lib);
  auto src = BuildCylindricalSource(lib, src_mesh, 3);
  const std::vector<Real> pts = {0.5, 0.5, 0.5, 0.2, 0.9, 0.1};
  auto cart_query = pcms::test::CreateDeviceCoordinateView(
    pts, pcms::csys::CreateCartesian(3), 3);
  auto cyl_query = pcms::test::CreateDeviceCoordinateView(
    pts, pcms::csys::CreateCylindricalRThetaZ(), 3);
  const auto& geometry = *src->GetGeometry();

  REQUIRE_THROWS_WITH(
    BindThrough(src, CartToCyl(), cyl_query.coordinate_view),
    ContainsSubstring("query coordinate system 'cylindrical_rthetaz', period "
                      "6.283185307 along axis 1 is not the geometry's "
                      "coordinate system 'cartesian'"));
  REQUIRE_THROWS_WITH(geometry.Bind(cart_query.coordinate_view),
                      ContainsSubstring("CreateMappedSpace"));
  REQUIRE(
    pcms::detail::Levels(*geometry.Bind(cyl_query.coordinate_view)).empty());
}

TEST_CASE("Bind with a map: a rebind reuses the bind in place")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh src_mesh(&lib);
  auto src = BuildCylindricalSource(lib, src_mesh, 1);
  const auto mapped = pcms::CreateMappedSpace(src, CartToCyl());
  const auto& geometry = *mapped->GetGeometry();
  auto first = pcms::test::CreateDeviceCoordinateView(
    {0.5, 0.5, 0.5, 0.2, 0.9, 0.1, 0.6, 0.6, 0.2},
    pcms::csys::CreateCartesian(3), 3);
  auto second = pcms::test::CreateDeviceCoordinateView(
    {0.9, 0.3, 0.4, 0.3, 0.4, 0.8}, pcms::csys::CreateCartesian(3), 3);
  auto f = src->CreateFunction<Real>("f");
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return x(0) + x(1) - x(2);
                      },
                      f),
                    f);
  auto bound = geometry.Bind(first.coordinate_view);
  const auto* previous = bound.get();
  bound = geometry.Rebind(std::move(bound), second.coordinate_view);
  REQUIRE(bound.get() == previous);
  REQUIRE(bound->GetGeometry() == mapped->GetGeometry());
  REQUIRE(bound->NumPoints() == 2);
  const auto fresh = geometry.Bind(second.coordinate_view);
  const auto got = pcms::test::EvaluateToHost(
    *mapped->CreatePointEvaluator<Real>(bound), f, ValueBasis{}, 1);
  const auto want = pcms::test::EvaluateToHost(
    *mapped->CreatePointEvaluator<Real>(fresh), f, ValueBasis{}, 1);
  for (size_t i = 0; i < 2; ++i) {
    REQUIRE(got(i, 0) == want(i, 0));
  }
  // held elsewhere, the bind is not reused
  const auto held = bound;
  bound = geometry.Rebind(bound, first.coordinate_view);
  REQUIRE(bound.get() != held.get());
}

TEST_CASE("Bind with a map: evaluator creation errors")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh src_mesh(&lib);
  auto src = BuildCylindricalSource(lib, src_mesh, 3);
  const std::vector<Real> cart_pts = {0.5, 0.5, 0.5, 0.2, 0.9, 0.1};
  auto query = pcms::test::CreateDeviceCoordinateView(
    cart_pts, pcms::csys::CreateCartesian(3), 3);

  // No in-tree backend evaluates integer fields at points, so a mapped bind
  // surfaces the backend's refusal; the T != Real guard of the conversion in
  // PointEvaluator::Evaluate is defensive.
  REQUIRE_THROWS_WITH(
    src->CreatePointEvaluator<GO>(BindThrough(
      src, CartToCyl(), query.coordinate_view, OutOfBoundsPolicy{})),
    ContainsSubstring("only supports fields of its own value type"));
}

TEST_CASE("Bind with a map: NEAREST_BOUNDARY follows the geometry")
{
  auto cart_to_cyl = CartToCyl();
  // (2, 0, 0.5) has r = 2, beyond the grid's r range
  const std::vector<Real> cart_pts = {0.5, 0.5, 0.5, 2.0, 0.0, 0.5};
  auto query = pcms::test::CreateDeviceCoordinateView(
    cart_pts, pcms::csys::CreateCartesian(3), 3);
  const OutOfBoundsPolicy nearest{OutOfBoundsMode::NEAREST_BOUNDARY};

  SECTION("a uniform grid extrapolates")
  {
    pcms::UniformGrid<3> grid;
    grid.bot_left = {0.1, -std::numbers::pi, 0.0};
    grid.edge_length = {1.5, 2 * std::numbers::pi, 1.0};
    grid.divisions = {6, 16, 4};
    auto src =
      CreateLagrangeSpace(pcms::uniform_grid::CreateGeometry(
                            grid, pcms::csys::CreateCylindricalRThetaZ()),
                          1, 1);
    auto bound = BindThrough(src, cart_to_cyl, query.coordinate_view, nearest);
    REQUIRE(bound->MissingPoints().extent(0) == 0);
  }

  SECTION("an Omega_h mesh rejects the mode")
  {
    auto lib = Omega_h::Library{};
    Omega_h::Mesh src_mesh(&lib);
    auto src = BuildCylindricalSource(lib, src_mesh, 1);
    REQUIRE_THROWS_WITH(
      BindThrough(src, cart_to_cyl, query.coordinate_view, nearest),
      ContainsSubstring("NEAREST_BOUNDARY"));
  }
}

TEST_CASE("Bind with a map: one map serves many fields, spaces and targets")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh src_mesh(&lib), tgt_a_mesh(&lib), tgt_b_mesh(&lib);
  auto src = BuildCylindricalSource(lib, src_mesh, 3);
  auto tgt_a = BuildCartesianTarget(lib, tgt_a_mesh, 3);
  auto tgt_b = BuildCartesianTarget(lib, tgt_b_mesh, 3, 0.8);
  auto b = src->CreateFunction<Real>(
    "b", {.scaling = ComponentScaling::Physical, .variance = values::Vector});
  auto e = src->CreateFunction<Real>(
    "e", {.scaling = ComponentScaling::Physical, .variance = values::Vector});
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                    const pcms::AnalyticValue& v) {
                        v(0) = x(0);
                        v(1) = 0.0;
                        v(2) = x(2);
                      },
                      b),
                    b);
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                    const pcms::AnalyticValue& v) {
                        v(0) = 2.0 * x(0);
                        v(1) = 0.0;
                        v(2) = -x(2);
                      },
                      e),
                    e);

  // One mapped space for every target; one bind per target serves every
  // field on the source space.
  const auto map = CartToCyl();
  const auto mapped = pcms::CreateMappedSpace(src, map);
  const auto to_a = pcms::CreateInterpolator<Real>(mapped, tgt_a);
  const auto to_b = pcms::CreateInterpolator<Real>(mapped, tgt_b);

  auto b_a = tgt_a->CreateFunction<Real>("b", {.variance = values::Vector});
  auto e_a = tgt_a->CreateFunction<Real>("e", {.variance = values::Vector});
  auto b_b = tgt_b->CreateFunction<Real>("b", {.variance = values::Vector});
  to_a->Apply(b, b_a);
  to_a->Apply(e, e_a);
  to_b->Apply(b, b_b);

  const auto coords = pcms::test::CopyCoordinatesToHost(
    tgt_a->GetLayout()->GetDOFHolderCoordinates().GetValues());
  const auto rb = b_a.GetDOFHolderDataHost().GetValues();
  const auto re = e_a.GetDOFHolderDataHost().GetValues();
  for (int i = 0; i < static_cast<int>(coords.extent(0)); ++i) {
    CAPTURE(i);
    REQUIRE_THAT(rb(i, 0), WithinAbs(coords(i, 0), pcms::test::EvalTol));
    REQUIRE_THAT(re(i, 0), WithinAbs(2.0 * coords(i, 0), pcms::test::EvalTol));
    REQUIRE_THAT(re(i, 2), WithinAbs(-coords(i, 2), pcms::test::EvalTol));
  }

  SECTION("a mapped bind serves every space on the source geometry")
  {
    auto scalars =
      CreateLagrangeSpace(src->GetGeometry(), 1, 1,
                          LagrangeOptions{.backend = LagrangeBackend::OmegaH});
    auto f = scalars->CreateFunction<Real>("f");
    pcms::Interpolate(
      pcms::test::AnalyticLike(
        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return x(0) + x(2); }, f),
      f);
    const auto bound =
      BindThrough(src, map, tgt_a->GetLayout()->GetDOFHolderCoordinates());
    const auto vectors = pcms::test::EvaluateToHost(
      *src->CreatePointEvaluator<Real>(bound), b, CartesianVector(), 3);
    const auto sums = pcms::test::EvaluateToHost(
      *scalars->CreatePointEvaluator<Real>(bound), f, ValueBasis{}, 1);
    for (int i = 0; i < static_cast<int>(coords.extent(0)); ++i) {
      const Real x = coords(i, 0), y = coords(i, 1), z = coords(i, 2);
      CAPTURE(i);
      REQUIRE_THAT(vectors(i, 1), WithinAbs(y, pcms::test::EvalTol));
      REQUIRE_THAT(sums(i, 0), WithinAbs(std::sqrt(x * x + y * y) + z,
                                         pcms::test::EvalTol));
    }
  }
}

TEST_CASE("Mapped spaces nest: a chain carries vectors through each map")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh src_mesh(&lib);
  auto src = BuildCylindricalSource(lib, src_mesh, 3);
  auto b = src->CreateFunction<Real>(
    "b", {.scaling = ComponentScaling::Physical, .variance = values::Vector});
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                    const pcms::AnalyticValue& v) {
                        v(0) = x(0);
                        v(1) = 0.0;
                        v(2) = x(2);
                      },
                      b),
                    b);
  // query points x' of a frame rotated by alpha about z: x = R(alpha) x'
  const Real alpha = 0.4;
  const auto rotation = pcms::CreateCoordinateMap<3, 3>(
    pcms::csys::CreateCartesian(3), pcms::csys::CreateCartesian(3),
    Rotation{alpha});
  const auto middle = pcms::CreateMappedSpace(src, CartToCyl());
  const auto chain = pcms::CreateMappedSpace(middle, rotation);
  // their images x are in the source's theta range [0, 1.6]
  const std::vector<Real> pts = {0.7, 0.3, 0.4, 0.5, 0.6, 0.9, 0.5, 0.5, 0.2};
  auto query = pcms::test::CreateDeviceCoordinateView(
    pts, pcms::csys::CreateCartesian(3), 3);
  const auto bound = chain->GetGeometry()->Bind(query.coordinate_view);
  const auto evaluator = chain->CreatePointEvaluator<Real>(bound);
  REQUIRE(evaluator->OutputBasis(CylindricalVector()) == CartesianVector());
  REQUIRE(src->CreatePointEvaluator<Real>(bound)->OutputBasis(
            CylindricalVector()) == CartesianVector());
  const int n = 3;
  // b is the position: in the rotated frame, the query point itself
  const auto rotated =
    pcms::test::EvaluateToHost(*evaluator, b, CartesianVector(), 3);
  // in the source's basis: (r, 0, z) at the source point
  Kokkos::View<Real**, DeviceMemorySpace> out("out", n, 3);
  evaluator->EvaluateInBasis(
    b, ValueView<Real, DeviceMemorySpace>(CylindricalVector(),
                                          pcms::MakeRank2View(out)));
  const auto cylindrical =
    Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, out);
  for (int i = 0; i < n; ++i) {
    CAPTURE(i);
    const auto k = 3 * static_cast<size_t>(i);
    for (int d = 0; d < 3; ++d) {
      REQUIRE_THAT(rotated(i, d), WithinAbs(pts[k + d], pcms::test::EvalTol));
    }
    REQUIRE_THAT(cylindrical(i, 0), WithinAbs(std::hypot(pts[k], pts[k + 1]),
                                              pcms::test::EvalTol));
    REQUIRE_THAT(cylindrical(i, 1), WithinAbs(0.0, pcms::test::EvalTol));
    REQUIRE_THAT(cylindrical(i, 2), WithinAbs(pts[k + 2], pcms::test::EvalTol));
  }

  SECTION("the transpose runs the chain backwards")
  {
    auto functional = src->CreateFunction<Real>(
      "l", {.scaling = ComponentScaling::Physical, .variance = values::Vector});
    auto direct = src->CreateFunction<Real>(
      "d", {.scaling = ComponentScaling::Physical, .variance = values::Vector});
    Kokkos::View<Real**, DeviceMemorySpace> loads("loads", n, 3);
    Kokkos::deep_copy(loads, 1.0);
    evaluator->EvaluateTranspose(
      ValueView<const Real, DeviceMemorySpace>(CartesianVector(),
                                               pcms::MakeConstRank2View(loads)),
      functional);
    // the same loads, rotated into the middle frame by hand: R(alpha) 1
    const Real c = std::cos(alpha), s = std::sin(alpha);
    auto host = Kokkos::create_mirror_view(loads);
    for (int i = 0; i < n; ++i) {
      host(i, 0) = c - s;
      host(i, 1) = s + c;
      host(i, 2) = 1.0;
    }
    Kokkos::deep_copy(loads, host);
    std::vector<Real> rotated(pts.size());
    for (std::size_t i = 0; i < pts.size(); i += 3) {
      rotated[i] = c * pts[i] - s * pts[i + 1];
      rotated[i + 1] = s * pts[i] + c * pts[i + 1];
      rotated[i + 2] = pts[i + 2];
    }
    auto middle_points = pcms::test::CreateDeviceCoordinateView(
      rotated, pcms::csys::CreateCartesian(3), 3);
    middle
      ->CreatePointEvaluator<Real>(
        middle->GetGeometry()->Bind(middle_points.coordinate_view))
      ->EvaluateTranspose(ValueView<const Real, DeviceMemorySpace>(
                            CartesianVector(), pcms::MakeConstRank2View(loads)),
                          direct);
    const auto got = functional.GetDOFHolderDataHost().GetValues();
    const auto want = direct.GetDOFHolderDataHost().GetValues();
    for (size_t i = 0; i < got.extent(0); ++i) {
      for (size_t d = 0; d < 3; ++d) {
        REQUIRE_THAT(got(i, d), WithinAbs(want(i, d), 1e-12));
      }
    }
  }
}

TEST_CASE("Mapped spaces nest: a request converts at the level of its system")
{
  // leaf: a Cartesian grid; middle: seen from (R, theta, Z); outer: from u
  pcms::UniformGrid<3> grid;
  grid.bot_left = {-2.0, -2.0, -1.0};
  grid.edge_length = {4.0, 4.0, 2.0};
  grid.divisions = {4, 4, 2};
  const auto cart = pcms::csys::CreateCartesian(3);
  const auto u = pcms::csys::CreateParameterSystem("u", 3);
  const auto leaf = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(grid, cart), 1, 3);
  const Real alpha = 0.4;
  const auto outer = pcms::CreateMappedSpace(
    pcms::CreateMappedSpace(leaf, pcms::CreateCylindricalToCartesian()),
    pcms::CreateCoordinateMap<3, 3>(u, pcms::csys::CreateCylindricalRThetaZ(),
                                    RotatedToCylindrical{alpha}));
  const ValueBasis u_vector{u, ComponentScaling::Physical, values::Vector};
  auto x = leaf->CreateFunction<Real>("x", CartesianVector());
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& p,
                                    const pcms::AnalyticValue& v) {
                        for (int d = 0; d < 3; ++d) {
                          v(d) = p(d);
                        }
                      },
                      x),
                    x);
  auto e_r = leaf->CreateFunction<Real>("e_r", CylindricalVector());
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*p*/,
                                    const pcms::AnalyticValue& v) {
                        v(0) = 1;
                        v(1) = 0;
                        v(2) = 0;
                      },
                      e_r),
                    e_r);
  const std::vector<Real> pts = {0.7, 0.3, 0.4, 0.5, 0.6, 0.9};
  const int n = 2;
  auto query = pcms::test::CreateDeviceCoordinateView(pts, u, 3);
  const auto evaluator = outer->CreatePointEvaluator<Real>(
    outer->GetGeometry()->Bind(query.coordinate_view));
  REQUIRE(evaluator->OutputBasis(CartesianVector()) == u_vector);
  const auto at = [&](const pcms::Function<Real>& f, const ValueBasis& basis) {
    Kokkos::View<Real**, DeviceMemorySpace> out("out", n, 3);
    evaluator->EvaluateInBasis(
      f, ValueView<Real, DeviceMemorySpace>(basis, pcms::MakeRank2View(out)));
    return Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, out);
  };
  const auto in_u = at(x, u_vector);
  const auto in_cyl = at(x, CylindricalVector());
  const auto in_cart = at(x, CartesianVector());
  const auto e_r_cyl = at(e_r, CylindricalVector());
  const auto e_r_u = at(e_r, u_vector);
  const Real c = std::cos(alpha), s = std::sin(alpha);
  for (int i = 0; i < n; ++i) {
    CAPTURE(i);
    const Real* p = &pts[3 * static_cast<std::size_t>(i)];
    const Real r = std::hypot(p[0], p[1]);
    // two conversions: the position in u is the point
    // one (in the middle system): (R, 0, Z); none (in the leaf's): R(alpha) u
    const Real want[5][3] = {{p[0], p[1], p[2]},
                             {r, 0, p[2]},
                             {c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]},
                             {1, 0, 0},
                             {p[0] / r, p[1] / r, 0}};
    const decltype(in_u)* got[5] = {&in_u, &in_cyl, &in_cart, &e_r_cyl, &e_r_u};
    for (int k = 0; k < 5; ++k) {
      for (int d = 0; d < 3; ++d) {
        CAPTURE(k, d);
        REQUIRE_THAT((*got[k])(i, d), WithinAbs(want[k][d], 1e-12));
      }
    }
  }
  // a system not on the chain
  Kokkos::View<Real**, DeviceMemorySpace> out("out", n, 3);
  REQUIRE_THROWS_AS(
    evaluator->EvaluateInBasis(
      x, ValueView<Real, DeviceMemorySpace>(
           ValueBasis{pcms::csys::CreateParameterSystem("v", 3),
                      ComponentScaling::Natural, values::Vector},
           pcms::MakeRank2View(out))),
    pcms::pcms_error);
}

TEST_CASE("Interpolator from a mapped space transfers across systems")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh src_mesh(&lib), tgt_mesh(&lib);
  auto src = BuildCylindricalSource(lib, src_mesh, 3);
  auto tgt = BuildCartesianTarget(lib, tgt_mesh, 3);
  auto b_src = src->CreateFunction<Real>(
    "b", {.scaling = ComponentScaling::Physical, .variance = values::Vector});
  auto b_tgt = tgt->CreateFunction<Real>("b", {.variance = values::Vector});
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                    const pcms::AnalyticValue& v) {
                        v(0) = x(0);
                        v(1) = 0.0;
                        v(2) = x(2);
                      },
                      b_src),
                    b_src);

  const auto op = pcms::CreateInterpolator<Real>(
    pcms::CreateMappedSpace(src, CartToCyl()), tgt);
  op->Apply(b_src, b_tgt);

  const auto coords = pcms::test::CopyCoordinatesToHost(
    tgt->GetLayout()->GetDOFHolderCoordinates().GetValues());
  const auto result = b_tgt.GetDOFHolderDataHost().GetValues();
  const int n = static_cast<int>(coords.extent(0));
  for (int i = 0; i < n; ++i) {
    CAPTURE(i);
    REQUIRE_THAT(result(i, 0), WithinAbs(coords(i, 0), pcms::test::EvalTol));
    REQUIRE_THAT(result(i, 1), WithinAbs(coords(i, 1), pcms::test::EvalTol));
    REQUIRE_THAT(result(i, 2), WithinAbs(coords(i, 2), pcms::test::EvalTol));
  }

  SECTION("the target's declared basis is written")
  {
    auto cylindrical = tgt->CreateFunction<Real>(
      "c", {.system = pcms::csys::CreateCylindricalRThetaZ(),
            .scaling = ComponentScaling::Physical,
            .variance = values::Vector});
    op->Apply(b_src, cylindrical);
    const auto c = cylindrical.GetDOFHolderDataHost().GetValues();
    for (int i = 0; i < n; ++i) {
      CAPTURE(i);
      REQUIRE_THAT(c(i, 0), WithinAbs(std::hypot(coords(i, 0), coords(i, 1)),
                                      pcms::test::EvalTol));
      REQUIRE_THAT(c(i, 1), WithinAbs(0.0, pcms::test::EvalTol));
      REQUIRE_THAT(c(i, 2), WithinAbs(coords(i, 2), pcms::test::EvalTol));
    }
    auto scalar = tgt->CreateFunction<Real>("s");
    REQUIRE_THROWS_WITH(op->Apply(b_src, scalar),
                        ContainsSubstring("cannot be re-expressed"));
  }

  SECTION("a mapped space checks its map and creates no fields")
  {
    REQUIRE_THROWS_WITH(
      pcms::CreateMappedSpace(src, pcms::CreateCylindricalToCartesian()),
      ContainsSubstring("not to the space's coordinate system"));
    REQUIRE_THROWS_WITH(pcms::CreateMappedSpace(src, nullptr),
                        ContainsSubstring("must not be null"));
    const auto mapped = pcms::CreateMappedSpace(src, CartToCyl());
    REQUIRE(pcms::detail::SameCoordinateSystem(mapped->GetCoordinateSystem(),
                                               tgt->GetCoordinateSystem()));
    REQUIRE_THROWS_WITH(
      mapped->CreateFunction<Real>("f", {.variance = values::Vector}),
      ContainsSubstring("inner space"));
    // a rebind locates the points again on the inner geometry
    const auto sites = tgt->GetLayout()->GetDOFHolderCoordinates();
    auto bound = mapped->GetGeometry()->Bind(sites);
    bound = mapped->GetGeometry()->Rebind(std::move(bound), sites);
    const auto rebound = pcms::test::EvaluateToHost(
      *mapped->CreatePointEvaluator<Real>(bound), b_src, CartesianVector(), 3);
    for (int i = 0; i < n; ++i) {
      CAPTURE(i);
      REQUIRE_THAT(rebound(i, 1), WithinAbs(coords(i, 1), pcms::test::EvalTol));
    }
  }

  SECTION("a plain Interpolator refuses to bridge coordinate systems")
  {
    REQUIRE_THROWS_WITH(pcms::CreateInterpolator<Real>(src, tgt),
                        ContainsSubstring("coordinate system"));
  }
}

TEST_CASE("Interpolator from a mapped space passes through values already in "
          "the target basis")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh src_mesh(&lib), tgt_mesh(&lib);
  auto src = BuildCylindricalSource(lib, src_mesh, 3);
  auto tgt = BuildCartesianTarget(lib, tgt_mesh, 3);
  // Cartesian components on a cylindrical space; linear in (r, theta, z) so
  // the interpolation is exact and any stray rotation would show.
  auto b_src =
    src->CreateFunction<Real>("b", {.system = pcms::csys::CreateCartesian(3),
                                    .variance = values::Vector});
  auto b_tgt = tgt->CreateFunction<Real>("b", {.variance = values::Vector});
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                    const pcms::AnalyticValue& v) {
                        v(0) = x(0);
                        v(1) = x(1);
                        v(2) = x(2);
                      },
                      b_src),
                    b_src);

  const auto op = pcms::CreateInterpolator<Real>(
    pcms::CreateMappedSpace(src, CartToCyl()), tgt);
  op->Apply(b_src, b_tgt);

  pcms::test::CheckAtHolders(
    b_tgt,
    [](const auto& x, size_t i, int c) {
      return c == 0 ? std::hypot(x(i, 0), x(i, 1))
                    : (c == 1 ? std::atan2(x(i, 1), x(i, 0)) : x(i, 2));
    },
    pcms::test::EvalTol);
}

TEST_CASE("Bind with a map: an evaluator whose values are re-expressed has no "
          "evaluation rows")
{
  auto lib = Omega_h::Library{};
  Omega_h::Mesh scalar_mesh(&lib), vector_mesh(&lib);
  auto scalar = BuildCylindricalSource(lib, scalar_mesh, 1);
  auto vector = BuildCylindricalSource(lib, vector_mesh, 3);
  auto query = pcms::test::CreateDeviceCoordinateView(
    {0.5, 0.5, 0.5, 0.2, 0.9, 0.1}, pcms::csys::CreateCartesian(3), 3);
  const auto has_rows = [&](const std::shared_ptr<const FunctionSpace>& space) {
    const auto evaluator = space->CreatePointEvaluator<Real>(
      BindThrough(space, CartToCyl(), query.coordinate_view));
    return pcms::detail::AsRowsSource(*evaluator) != nullptr;
  };
  CHECK(has_rows(scalar));
  CHECK_FALSE(has_rows(vector));
  // without a map the vector evaluator's values are not re-expressed
  auto own = pcms::test::CreateDeviceCoordinateView(
    {0.5, 0.5, 0.5}, pcms::csys::CreateCylindricalRThetaZ(), 3);
  CHECK(pcms::detail::AsRowsSource(*vector->CreatePointEvaluator<Real>(
          vector->GetGeometry()->Bind(own.coordinate_view))) != nullptr);
}
