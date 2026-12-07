#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <pcms/field/detail/value_transform.hpp>
#include <pcms/field/coordinate_map.hpp>
#include <pcms/transfer/copy.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/transfer/detail/projection.hpp>
#include <pcms/utility/arrays.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#include "embedding_test_utils.hpp"
#include <cstdint>
#include <numbers>
#include <random>
#include <string_view>
#include <vector>

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using pcms::DeviceMemorySpace;
using pcms::Real;
using pcms::test::Annulus;

namespace
{

// the analytic Jacobian J(j, i) = d x_j / d xi_i of the annulus
std::array<std::array<Real, 2>, 2> AnnulusJacobian(Real xi1, Real xi2)
{
  const Real rho = Annulus::Rho(xi1);
  const Real theta = Annulus::Theta(xi2);
  return {{{0.5 * std::cos(theta), -2.0 * rho * std::sin(theta)},
           {0.5 * std::sin(theta), 2.0 * rho * std::cos(theta)}}};
}

const std::vector<Real> Params = {0.31, 0.42, 0.77, 0.13, 0.5, 0.95, 0.05, 0.6};
// the position is a spline of 32 x 32 cells: a smooth map is reproduced to
// roughly its fourth derivative times h^4
constexpr Real SplineTol = 2e-6;

struct Fixture
{
  std::shared_ptr<const pcms::Function<Real>> position =
    pcms::test::MakeSplinePosition(pcms::test::MakeUnitSquareGrid(32),
                                   Annulus::Position);
  std::shared_ptr<const pcms::CoordinateMap> map =
    pcms::CreateCoordinateMap(position);
  pcms::test::DeviceCoordinates xi = pcms::test::CreateDeviceCoordinateView(
    Params, map->GetSourceCoordinateSystem(), 2);
};

} // namespace

TEST_CASE("The coordinate map of a position maps parameter points and gives "
          "its Jacobian",
          "[embedding]")
{
  const Fixture f;
  CHECK(f.map->GetTargetCoordinateSystem()->Kind() == "cylindrical_rz");
  CHECK(f.map->GetSourceCoordinateSystem()->Kind() == "xi");
  const auto bound = f.map->Bind(f.xi.coordinate_view);
  const auto mapped =
    pcms::test::CopyCoordinatesToHost(pcms::detail::Mapped(*bound));
  const auto jacobian_view = pcms::detail::Jacobian(*bound);
  Kokkos::View<Real***, pcms::HostMemorySpace> jacobian("j", 4, 2, 2);
  Kokkos::View<Real***, DeviceMemorySpace> device("j", 4, 2, 2);
  Kokkos::parallel_for(
    "copy", Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, 4),
    KOKKOS_LAMBDA(const pcms::LO p) {
      for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
          device(p, i, j) = jacobian_view(p, i, j);
        }
      }
    });
  pcms::DeepCopyMismatchLayouts(jacobian, device);
  for (int p = 0; p < 4; ++p) {
    const Real xi1 = Params[std::size_t{2} * p];
    const Real xi2 = Params[2 * p + 1];
    const auto x = Annulus::Position(xi1, xi2);
    const auto j = AnnulusJacobian(xi1, xi2);
    CAPTURE(p);
    CHECK_THAT(mapped(p, 0), WithinAbs(x[0], SplineTol));
    CHECK_THAT(mapped(p, 1), WithinAbs(x[1], SplineTol));
    for (int a = 0; a < 2; ++a) {
      for (int b = 0; b < 2; ++b) {
        CHECK_THAT(jacobian(p, a, b), WithinAbs(j[a][b], 100 * SplineTol));
      }
    }
  }
}

TEST_CASE("Coordinates are never converted", "[embedding]")
{
  const Fixture f;
  const auto cylindrical = pcms::csys::CreateCylindricalRZ();
  const auto coordinates = pcms::ValueBasis::Coordinates(cylindrical);
  CHECK(pcms::detail::PlanConversion(coordinates, coordinates, *cylindrical,
                                     f.map->GetSourceCoordinateSystem().get())
          .Identity());
  CHECK_THROWS_WITH(
    pcms::detail::PlanConversion(
      coordinates,
      pcms::ValueBasis::Coordinates(pcms::csys::CreateCylindricalRThetaZ()),
      *cylindrical, nullptr),
    ContainsSubstring("never converted"));
  CHECK_THROWS_WITH(pcms::detail::PlanConversion(
                      coordinates, pcms::ValueBasis{}, *cylindrical, nullptr),
                    ContainsSubstring("never converted"));
  // coordinates are not scalars, and coordinates of different coordinate
  // systems differ
  CHECK_FALSE(coordinates == pcms::ValueBasis{});
  CHECK_FALSE(coordinates == pcms::ValueBasis::Coordinates(
                               pcms::csys::CreateCylindricalRThetaZ()));
  CHECK(f.position->GetData().GetValueBasis() == coordinates);
}

TEST_CASE("The coordinate map of a position refuses what it cannot do",
          "[embedding]")
{
  const auto geometry = pcms::test::MakeUnitSquareGrid(4);
  CHECK_THROWS_WITH(pcms::CreateCoordinateMap(nullptr),
                    ContainsSubstring("must not be null"));
  // values that are not coordinates
  const auto space = pcms::CreateSplineSpace(geometry, 2);
  const auto scalars = std::make_shared<pcms::Function<Real>>(
    space->CreateFunction<Real>("x", pcms::ValueBasis{}));
  CHECK_THROWS_WITH(pcms::CreateCoordinateMap(scalars),
                    ContainsSubstring("must be coordinates"));
  // two components are not the coordinates of a 3D coordinate system
  CHECK_THROWS_WITH(
    space->CreateFunction<Real>(
      "x", pcms::ValueBasis::Coordinates(pcms::csys::CreateCartesian(3))),
    ContainsSubstring("require 3 components"));
}

namespace
{

// An embedded annulus sector, and a P1 space on its parameter grid put on it.
struct EmbeddedFixture
{
  std::shared_ptr<const pcms::Geometry> grid =
    pcms::test::MakeUnitSquareGrid(32);
  std::shared_ptr<const pcms::Function<Real>> position =
    pcms::test::MakeSplinePosition(grid, Annulus::Position);
  std::shared_ptr<const pcms::EmbeddedGeometry> embedded =
    pcms::CreateEmbeddedGeometry(grid, position);
  std::shared_ptr<const pcms::FunctionSpace> parameters =
    pcms::CreateLagrangeSpace(grid, 1, 1);
  std::shared_ptr<const pcms::FunctionSpace> space =
    pcms::CreateEmbeddedSpace(embedded, parameters);
};

// The function fn(i, xi, v) of the parameters on the embedded space of `f`.
template <typename F>
pcms::Function<Real> InParameters(const EmbeddedFixture& f, const F& fn)
{
  auto on_grid = f.parameters->CreateFunction<Real>("f");
  pcms::Interpolate(pcms::test::AnalyticLike(fn, on_grid), on_grid);
  auto field = f.space->CreateFunction<Real>("f");
  pcms::CreateCopy<Real>(f.parameters, f.space)->Apply(on_grid, field);
  return field;
}

// f = xi1 + 2 xi2 at the points of `bound`
std::vector<Real> EvaluateLinearInParameters(
  const EmbeddedFixture& f,
  const std::shared_ptr<const pcms::BoundPoints>& bound)
{
  const auto field = InParameters(
    f,
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& xi) { return xi(0) + 2 * xi(1); });
  const auto evaluator = f.space->CreatePointEvaluator<Real>(bound);
  Kokkos::View<Real**, DeviceMemorySpace> out("out", bound->NumPoints(), 1);
  evaluator->Evaluate(field, pcms::test::TagLike(field, out));
  const auto host =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), out);
  return std::vector<Real>(host.data(), host.data() + host.extent(0));
}

// The metric at the points of `bound`, on the host: g ([point][4]) and the
// volume factor.
struct HostFactors
{
  Kokkos::View<Real**, pcms::DeviceMemorySpace>::host_mirror_type metric;
  Kokkos::View<Real*, pcms::DeviceMemorySpace>::host_mirror_type volume;
};

HostFactors FactorsOnHost(const pcms::BoundPoints& bound)
{
  const auto n = bound.NumPoints();
  Kokkos::View<Real**, DeviceMemorySpace> metric("g", n, 4);
  Kokkos::View<Real*, DeviceMemorySpace> volume("v", n);
  const auto g = bound.Metric();
  const auto v = bound.VolumeFactor();
  Kokkos::parallel_for(
    "copy", Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, n),
    KOKKOS_LAMBDA(const pcms::LO p) {
      for (int a = 0; a < 2; ++a) {
        for (int b = 0; b < 2; ++b) {
          metric(p, 2 * a + b) = g(p, a, b);
        }
      }
      volume(p) = v(p);
    });
  return {Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), metric),
          Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), volume)};
}

} // namespace

TEST_CASE("An embedded geometry locates physical points by inverting the "
          "position",
          "[embedding][embedded_geometry]")
{
  const EmbeddedFixture f;
  CHECK(f.embedded->GetCoordinateSystem()->Kind() == "cylindrical_rz");
  CHECK(f.embedded->GetParameterMap()->GetSourceCoordinateSystem() ==
        f.grid->GetCoordinateSystem());
  CHECK(f.embedded->GetPosition() == f.position);
  CHECK(f.embedded->GetMetric() == nullptr);

  std::vector<Real> physical;
  std::vector<Real> expected;
  for (int i = 0; i < 4; ++i) {
    const auto x = Annulus::Position(Params[std::size_t{2} * i],
                                     Params[std::size_t{2} * i + 1]);
    physical.insert(physical.end(), x.begin(), x.end());
    expected.push_back(Params[std::size_t{2} * i] +
                       2 * Params[std::size_t{2} * i + 1]);
  }
  const auto bound = pcms::test::Bind(*f.embedded, physical);
  CHECK(bound->NumPoints() == 4);
  // the parameters are recovered to the error of the position's spline
  const auto values = EvaluateLinearInParameters(f, bound);
  for (int i = 0; i < 4; ++i) {
    CAPTURE(i);
    CHECK_THAT(values[i], WithinAbs(expected[i], 1e-5));
  }
}

TEST_CASE("The metric of an embedded geometry is the one its position "
          "induces",
          "[embedding][embedded_geometry]")
{
  const EmbeddedFixture f;
  const auto bound = pcms::test::BindParameters(*f.embedded, Params);
  const auto factors = FactorsOnHost(*bound);
  for (int p = 0; p < 4; ++p) {
    const Real xi1 = Params[std::size_t{2} * p];
    const Real xi2 = Params[std::size_t{2} * p + 1];
    const Real rho = Annulus::Rho(xi1);
    const auto x = Annulus::Position(xi1, xi2);
    CAPTURE(p);
    // g = diag(0.25, 4 rho^2)
    CHECK_THAT(factors.metric(p, 0), WithinAbs(0.25, 100 * SplineTol));
    CHECK_THAT(factors.metric(p, 3), WithinAbs(4 * rho * rho, 100 * SplineTol));
    CHECK_THAT(factors.metric(p, 1), WithinAbs(0.0, 100 * SplineTol));
    // sqrt(det g) = rho, times the volume factor of (R, Z), R
    CHECK_THAT(factors.volume(p), WithinAbs(rho * x[0], 100 * SplineTol));
  }
}

TEST_CASE("Seen from the parameter system, parameter-system vectors evaluate "
          "as stored and physical vectors pull back",
          "[embedding][embedded_geometry]")
{
  const EmbeddedFixture f;
  const auto space = pcms::CreateEmbeddedSpace(
    f.embedded, pcms::CreateLagrangeSpace(f.grid, 1, 2));
  const auto xi = f.grid->GetCoordinateSystem();
  // parameter points, located on the embedded geometry at their images
  const auto points = pcms::test::CreateDeviceCoordinateView(Params, xi, 2);
  const auto bound =
    pcms::CreateMappedSpace(space, f.embedded->GetParameterMap())
      ->GetGeometry()
      ->Bind(points.coordinate_view);
  CHECK(bound->GetCoordinateSystem() == xi);
  const auto evaluator = space->CreatePointEvaluator<Real>(bound);
  const pcms::ValueBasis natural{.system = xi,
                                 .scaling = pcms::ComponentScaling::Natural,
                                 .variance = pcms::values::Vector};
  // e1 of the parameter system
  auto e1 = space->CreateFunction<Real>("e1", natural);
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/,
                                    const pcms::AnalyticValue& v) {
                        v(0) = 1;
                        v(1) = 0;
                      },
                      e1),
                    e1);
  CHECK(evaluator->OutputBasis(e1.GetData().GetValueBasis()) == natural);
  const auto e1_values = pcms::test::EvaluateToHost(*evaluator, e1, natural, 2);
  // the unit R vector: J^-1 (1, 0) in parameter components
  auto unit_r = space->CreateFunction<Real>(
    "R", {.system = f.embedded->GetCoordinateSystem(),
          .scaling = pcms::ComponentScaling::Natural,
          .variance = pcms::values::Vector});
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/,
                                    const pcms::AnalyticValue& v) {
                        v(0) = 1;
                        v(1) = 0;
                      },
                      unit_r),
                    unit_r);
  CHECK(evaluator->OutputBasis(unit_r.GetData().GetValueBasis()) == natural);
  const auto pulled =
    pcms::test::EvaluateToHost(*evaluator, unit_r, natural, 2);
  for (int p = 0; p < 4; ++p) {
    CAPTURE(p);
    CHECK_THAT(e1_values(p, 0), WithinAbs(1.0, pcms::test::ExactTol));
    CHECK_THAT(e1_values(p, 1), WithinAbs(0.0, pcms::test::ExactTol));
    const auto j = AnnulusJacobian(Params[std::size_t{2} * p],
                                   Params[std::size_t{2} * p + 1]);
    const Real det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
    CHECK_THAT(pulled(p, 0), WithinAbs(j[1][1] / det, 1e-4));
    CHECK_THAT(pulled(p, 1), WithinAbs(-j[1][0] / det, 1e-4));
  }
}

namespace
{

// (x, y) -> (x, y), from Cartesian coordinates to another system
struct SameCoordinates
{
  KOKKOS_FUNCTION void operator()(const Kokkos::Array<Real, 2>& x,
                                  Kokkos::Array<Real, 2>& out,
                                  Kokkos::Array<Real, 4>& jacobian) const
  {
    out = x;
    jacobian = {1, 0, 0, 1};
  }
};

} // namespace

TEST_CASE("Physical components in the parameter system take their metric "
          "from an embedded level above only",
          "[embedding][embedded_geometry]")
{
  const EmbeddedFixture f;
  const auto space = pcms::CreateLagrangeSpace(f.grid, 1, 2);
  const auto xi = f.grid->GetCoordinateSystem();
  auto e1 = space->CreateFunction<Real>(
    "e1", {.system = xi,
           .scaling = pcms::ComponentScaling::Natural,
           .variance = pcms::values::Vector});
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/,
                                    const pcms::AnalyticValue& v) {
                        v(0) = 1;
                        v(1) = 0;
                      },
                      e1),
                    e1);
  const pcms::ValueBasis physical{.system = xi,
                                  .scaling = pcms::ComponentScaling::Physical,
                                  .variance = pcms::values::Vector};
  const auto in_physical = [&](std::shared_ptr<const pcms::BoundPoints> bound) {
    Kokkos::View<Real**, DeviceMemorySpace> out("out", 4, 2);
    space->CreatePointEvaluator<Real>(std::move(bound))
      ->EvaluateInBasis(e1, pcms::ValueView<Real, DeviceMemorySpace>(
                              physical, pcms::MakeRank2View(out)));
    return Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace{}, out);
  };
  // under the embedded geometry: |e1| = sqrt(g_11) = 0.5
  const auto values =
    in_physical(pcms::test::BindParameters(*f.embedded, Params));
  for (int p = 0; p < 4; ++p) {
    CAPTURE(p);
    CHECK_THAT(values(p, 0), WithinAbs(0.5, 100 * SplineTol));
    CHECK_THAT(values(p, 1), WithinAbs(0.0, 100 * SplineTol));
  }
  // under a map onto the parameter system: no metric
  const auto mapped = pcms::CreateMappedSpace(
    space, pcms::CreateCoordinateMap<2, 2>(pcms::csys::CreateCartesian(2), xi,
                                           SameCoordinates{}));
  const auto points = pcms::test::CreateDeviceCoordinateView(
    Params, pcms::csys::CreateCartesian(2), 2);
  CHECK_THROWS_WITH(
    in_physical(mapped->GetGeometry()->Bind(points.coordinate_view)),
    ContainsSubstring("no metric"));
}

namespace
{

// The evaluation at point p is the DOFs of holder p: a linear map with a
// transpose, on any geometry with as many DOF holders as points.
class SampleEvaluator final : public pcms::PointEvaluator<Real>
{
public:
  SampleEvaluator(std::shared_ptr<const pcms::BoundPoints> bound,
                  std::shared_ptr<const pcms::FieldLayout> layout)
    : PointEvaluator(std::move(bound), pcms::DifferentialOperator::Value,
                     std::move(layout))
  {
  }

  [[nodiscard]] bool SupportsTranspose() const noexcept override
  {
    return true;
  }

  void EvaluateImpl(
    const pcms::Field<Real>& field,
    pcms::ValueView<Real, DeviceMemorySpace> values) const override
  {
    const auto dofs = field.GetDOFHolderData().GetValues();
    const auto out = values.GetValues();
    const int nc = static_cast<int>(out.extent(1));
    pcms::detail::ForEach(
      "sample", NumPoints(), KOKKOS_LAMBDA(const pcms::LO p) {
        for (int c = 0; c < nc; ++c) {
          out(p, c) = dofs(p, c);
        }
      });
  }

  void EvaluateTransposeImpl(
    pcms::Rank2View<const Real, DeviceMemorySpace> values,
    pcms::Field<Real>& functional, Real beta) const override
  {
    const auto current = functional.GetDOFHolderData();
    const auto old = current.GetValues();
    Kokkos::View<Real**, DeviceMemorySpace> sum("sum", old.extent(0),
                                                old.extent(1));
    const int nc = static_cast<int>(old.extent(1));
    const pcms::LO np = NumPoints();
    pcms::detail::ForEach(
      "sample_transpose", static_cast<pcms::LO>(old.extent(0)),
      KOKKOS_LAMBDA(const pcms::LO h) {
        for (int c = 0; c < nc; ++c) {
          sum(h, c) = (beta != 0 ? beta * old(h, c) : 0.0) +
                      (h < np ? values(h, c) : 0.0);
        }
      });
    functional.SetDOFHolderData(pcms::ValueView<const Real, DeviceMemorySpace>(
      current.GetBasis(), pcms::MakeConstRank2View(sum)));
  }
};

class SampleFactory final : public pcms::PointEvaluatorFactory
{
public:
  explicit SampleFactory(std::shared_ptr<const pcms::FunctionSpace> space)
    : space_(std::move(space))
  {
  }
  std::shared_ptr<const pcms::Geometry> GetGeometry() const noexcept override
  {
    return space_->GetGeometry();
  }
  bool Supports(pcms::DifferentialOperator op) const noexcept override
  {
    return op == pcms::DifferentialOperator::Value;
  }

protected:
  pcms::PointEvaluatorVariant CreatePointEvaluatorImpl(
    pcms::Type, std::shared_ptr<const pcms::BoundPoints> bound,
    pcms::DifferentialOperator) const override
  {
    return std::unique_ptr<pcms::PointEvaluator<Real>>(
      std::make_unique<SampleEvaluator>(std::move(bound), space_->GetLayout()));
  }

private:
  std::shared_ptr<const pcms::FunctionSpace> space_;
};

// Random values, on the device.
Kokkos::View<Real**, DeviceMemorySpace> RandomDeviceValues(std::size_t rows,
                                                           std::size_t cols,
                                                           std::mt19937& rng)
{
  std::uniform_real_distribution<Real> uniform(-1.0, 1.0);
  Kokkos::View<Real**, DeviceMemorySpace> values("random", rows, cols);
  auto host = Kokkos::create_mirror_view(values);
  for (std::size_t i = 0; i < rows; ++i) {
    for (std::size_t c = 0; c < cols; ++c) {
      host(i, c) = uniform(rng);
    }
  }
  Kokkos::deep_copy(values, host);
  return values;
}

// The plain pairing of two host views of the same shape.
template <typename A, typename B>
Real Pairing(const A& a, const B& b)
{
  Real sum = 0;
  for (std::size_t i = 0; i < a.extent(0); ++i) {
    for (std::size_t c = 0; c < a.extent(1); ++c) {
      sum += a(i, c) * b(i, c);
    }
  }
  return sum;
}

} // namespace

TEST_CASE("EvaluateTranspose through an embedded space is the transpose of "
          "Evaluate",
          "[embedding][embedded_geometry][adjoint]")
{
  const EmbeddedFixture f;
  const auto grid_space = pcms::CreateLagrangeSpace(f.grid, 1, 2);
  const auto sampled = std::make_shared<pcms::FunctionSpace>(
    grid_space->GetLayout(), std::make_shared<SampleFactory>(grid_space),
    f.grid);
  const auto space = pcms::CreateEmbeddedSpace(f.embedded, sampled);
  const auto bound = pcms::test::BindParameters(*f.embedded, Params);
  const auto evaluator = space->CreatePointEvaluator<Real>(bound);
  REQUIRE(evaluator->SupportsTranspose());
  std::mt19937 rng(23);
  // two independent scalars
  auto x = space->CreateFunction<Real>("x");
  auto functional = space->CreateFunction<Real>("functional");
  const auto basis = evaluator->OutputBasis(x.GetData().GetValueBasis());
  const auto dofs =
    RandomDeviceValues(grid_space->GetLayout()->GetNumDofHolder(), 2, rng);
  x.SetDOFHolderData(pcms::ValueView<const Real, DeviceMemorySpace>(
    x.GetData().GetValueBasis(), pcms::MakeConstRank2View(dofs)));
  const auto y = RandomDeviceValues(4, 2, rng);
  Kokkos::View<Real**, DeviceMemorySpace> ex("Ex", 4, 2);
  evaluator->Evaluate(x, pcms::ValueView<Real, DeviceMemorySpace>(
                           basis, pcms::MakeRank2View(ex)));
  evaluator->EvaluateTranspose(pcms::ValueView<const Real, DeviceMemorySpace>(
                                 basis, pcms::MakeConstRank2View(y)),
                               functional);
  const auto host = [](const Kokkos::View<Real**, DeviceMemorySpace>& v) {
    return Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), v);
  };
  const Real lhs = Pairing(host(ex), host(y));
  const Real rhs =
    Pairing(host(dofs), functional.GetDOFHolderDataHost().GetValues());
  CAPTURE(lhs, rhs);
  CHECK_THAT(lhs, WithinAbs(rhs, 1e-12 * (1 + std::abs(rhs))));
}

TEST_CASE("An embedded geometry binds points of its parameter system without "
          "a search",
          "[embedding][embedded_geometry]")
{
  const EmbeddedFixture f;
  const auto bound = pcms::test::BindParameters(*f.embedded, Params);
  // the field is evaluated at exactly the parameters given
  const auto values = EvaluateLinearInParameters(f, bound);
  for (int i = 0; i < 4; ++i) {
    CHECK_THAT(values[i], WithinAbs(Params[std::size_t{2} * i] +
                                      2 * Params[std::size_t{2} * i + 1],
                                    pcms::test::ExactTol));
  }
  // the Jacobian of its level is the position's
  const auto jacobian = pcms::detail::Levels(*bound).front().jacobian_inverse;
  Kokkos::View<Real*, DeviceMemorySpace> j00("j00", 1);
  Kokkos::parallel_for(
    "copy", Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, 1),
    KOKKOS_LAMBDA(const pcms::LO) { j00(0) = jacobian(0, 0, 0); });
  const auto host =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), j00);
  CHECK_THAT(host(0), WithinAbs(AnnulusJacobian(Params[0], Params[1])[0][0],
                                100 * SplineTol));
  // outside the parameter grid
  CHECK_THROWS(pcms::test::BindParameters(*f.embedded, {1.5, 0.5}));
  const auto missing = pcms::test::BindParameters(
    *f.embedded, {1.5, 0.5},
    pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL, -7.0});
  CHECK(missing->MissingPoints().extent(0) == 1);
  CHECK(EvaluateLinearInParameters(f, missing)[0] == -7.0);
}

TEST_CASE("The located points of a bind in the parameter system are their "
          "images in the coordinate system",
          "[embedding][embedded_geometry]")
{
  const EmbeddedFixture f;
  const auto bound = pcms::test::BindParameters(*f.embedded, Params);
  const auto located = bound->LocatedPoints();
  CHECK(located.GetCoordinateSystem() == f.embedded->GetCoordinateSystem());
  const auto host = pcms::test::CopyCoordinatesToHost(located.GetValues());
  REQUIRE(host.extent(1) == 2);
  for (int p = 0; p < 4; ++p) {
    CAPTURE(p);
    const auto x = Annulus::Position(Params[std::size_t{2} * p],
                                     Params[std::size_t{2} * p + 1]);
    CHECK_THAT(host(p, 0), WithinAbs(x[0], SplineTol));
    CHECK_THAT(host(p, 1), WithinAbs(x[1], SplineTol));
  }
}

namespace
{

// A P1 space on a grid of the (R, Z) plane around the annulus sector of `f`.
std::shared_ptr<const pcms::FunctionSpace> PlaneSpace(const EmbeddedFixture& f)
{
  pcms::UniformGrid<2> box;
  box.bot_left = {1.3, 0.0};
  box.edge_length = {1.8, 1.1};
  box.divisions = {36, 22};
  return pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(box, f.embedded->GetCoordinateSystem()),
    1, 1);
}

// R + 2 Z on `plane`
pcms::Function<Real> LinearInRZ(const pcms::FunctionSpace& plane)
{
  auto source = plane.CreateFunction<Real>("f");
  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return x(0) + 2 * x(1); },
      source),
    source);
  return source;
}

// Checks that `target` is R + 2 Z at the parameters Params, to `tolerance`.
void CheckLinearInRZ(const EmbeddedFixture& f,
                     const pcms::Function<Real>& target, Real tolerance)
{
  const auto bound = pcms::test::BindParameters(*f.embedded, Params);
  const auto values =
    pcms::test::EvaluateToHost(*f.space->CreatePointEvaluator<Real>(bound),
                               target, target.GetData().GetValueBasis());
  for (int p = 0; p < 4; ++p) {
    CAPTURE(p);
    const auto x = Annulus::Position(Params[std::size_t{2} * p],
                                     Params[std::size_t{2} * p + 1]);
    CHECK_THAT(values(p, 0), WithinAbs(x[0] + 2 * x[1], tolerance));
  }
}

} // namespace

TEST_CASE("A source on another geometry projects onto an embedded space",
          "[embedding][embedded_geometry][transfer]")
{
  const EmbeddedFixture f;
  const auto plane = PlaneSpace(f);
  const auto source = LinearInRZ(*plane);
  for (const bool control_variate : {false, true}) {
    CAPTURE(control_variate);
    auto target = f.space->CreateFunction<Real>("f");
    pcms::detail::ProjectionOptions options;
    options.quadrature = pcms::MapQuadrature(
      f.embedded,
      pcms::CreateGaussQuadrature(f.embedded->GetParameterGeometry(), 2));
    options.control_variate = control_variate;
    pcms::detail::CreateProjection(plane, f.space, options)
      ->Apply(source, target);
    CheckLinearInRZ(f, target, 5e-3);
  }
  // the default quadrature
  auto target = f.space->CreateFunction<Real>("f");
  pcms::CreateProjection(plane, f.space)->Apply(source, target);
  CheckLinearInRZ(f, target, 5e-3);
}

TEST_CASE("The DOF holders of an embedded space are positioned in its "
          "coordinate system",
          "[embedding][embedded_geometry]")
{
  const EmbeddedFixture f;
  const auto xi = f.space->GetLayout()->GetDOFHolderCoordinates();
  CHECK(xi.GetCoordinateSystem() == f.grid->GetCoordinateSystem());
  const auto positions = f.space->GetDOFHolderCoordinates();
  CHECK(positions.GetCoordinateSystem() == f.embedded->GetCoordinateSystem());
  const auto a = pcms::test::CopyCoordinatesToHost(xi.GetValues());
  const auto x = pcms::test::CopyCoordinatesToHost(positions.GetValues());
  REQUIRE(x.extent(0) == a.extent(0));
  for (std::size_t i = 0; i < a.extent(0); ++i) {
    CAPTURE(i);
    const auto expected = Annulus::Position(a(i, 0), a(i, 1));
    CHECK_THAT(x(i, 0), WithinAbs(expected[0], SplineTol));
    CHECK_THAT(x(i, 1), WithinAbs(expected[1], SplineTol));
  }
}

TEST_CASE("A source on another geometry interpolates onto an embedded space",
          "[embedding][embedded_geometry][transfer]")
{
  const EmbeddedFixture f;
  const auto plane = PlaneSpace(f);
  const auto source = LinearInRZ(*plane);
  auto target = f.space->CreateFunction<Real>("f");
  pcms::CreateInterpolator<Real>(plane, f.space)->Apply(source, target);
  const auto x = pcms::test::CopyCoordinatesToHost(
    f.space->GetDOFHolderCoordinates().GetValues());
  const auto values = target.GetDOFHolderDataHost().GetValues();
  for (std::size_t i = 0; i < x.extent(0); ++i) {
    CAPTURE(i);
    CHECK_THAT(values(i, 0), WithinAbs(x(i, 0) + 2 * x(i, 1), 1e-12));
  }
}

namespace
{

int num_search_rounds = 0;

void CountSearchRounds(const char* name, std::uint32_t, std::uint64_t*)
{
  if (std::string_view(name) == "embedded_start_round") {
    ++num_search_rounds;
  }
}

} // namespace

TEST_CASE("Two spaces on one embedding transfer without a search, as through "
          "a search",
          "[embedding][embedded_geometry][transfer]")
{
  const EmbeddedFixture f;
  const auto source = InParameters(
    f, KOKKOS_LAMBDA(const pcms::AnalyticPoint& xi) {
      return xi(0) * xi(1) + 2 * xi(1);
    });
  // P0 on the embedding, and on another embedding of the same position
  const auto p0 = [&](std::shared_ptr<const pcms::EmbeddedGeometry> embedded) {
    return pcms::CreateEmbeddedSpace(std::move(embedded),
                                     pcms::CreateLagrangeSpace(f.grid, 0, 1));
  };
  const auto transfer =
    [&](const std::shared_ptr<const pcms::FunctionSpace>& target_space,
        bool interpolate) {
      auto target = target_space->CreateFunction<Real>("g");
      if (interpolate) {
        pcms::CreateInterpolator<Real>(f.space, target_space)
          ->Apply(source, target);
      } else {
        pcms::CreateProjection(f.space, target_space)->Apply(source, target);
      }
      const auto values = target.GetDOFHolderDataHost().GetValues();
      return std::vector<Real>(values.data_handle(),
                               values.data_handle() + values.extent(0));
    };
  num_search_rounds = 0;
  Kokkos::Tools::Experimental::set_begin_parallel_reduce_callback(
    CountSearchRounds);
  const auto same = p0(f.embedded);
  const auto interpolated = transfer(same, true);
  const auto projected = transfer(same, false);
  const int rounds = num_search_rounds;
  const auto other = p0(pcms::CreateEmbeddedGeometry(f.grid, f.position));
  const auto searched_interpolated = transfer(other, true);
  const auto searched_projected = transfer(other, false);
  Kokkos::Tools::Experimental::set_begin_parallel_reduce_callback(nullptr);
  CHECK(rounds == 0);
  CHECK(num_search_rounds > 0);
  REQUIRE(interpolated.size() == searched_interpolated.size());
  for (std::size_t i = 0; i < interpolated.size(); ++i) {
    CAPTURE(i);
    CHECK_THAT(interpolated[i], WithinAbs(searched_interpolated[i], 1e-9));
    CHECK_THAT(projected[i], WithinAbs(searched_projected[i], 1e-9));
  }
}

TEST_CASE("An embedded geometry applies the out-of-bounds policy to points "
          "outside its image",
          "[embedding][embedded_geometry]")
{
  const EmbeddedFixture f;
  // inside the sector, the hole of the annulus, and outside
  const std::vector<Real> points = {
    Annulus::Rc + 0.75, 0.3, Annulus::Rc, 0.0, 5.0, 5.0};
  CHECK_THROWS_AS(pcms::test::Bind(*f.embedded, points), pcms::pcms_error);
  CHECK_THROWS_AS(pcms::test::Bind(*f.embedded, points,
                                   pcms::OutOfBoundsPolicy{
                                     pcms::OutOfBoundsMode::NEAREST_BOUNDARY}),
                  pcms::pcms_error);
  const auto bound = pcms::test::Bind(
    *f.embedded, points,
    pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL, -7.0});
  CHECK(bound->FoundPoints().extent(0) == 1);
  CHECK(bound->MissingPoints().extent(0) == 2);
  const auto values = EvaluateLinearInParameters(f, bound);
  CHECK(values[1] == -7.0);
  CHECK(values[2] == -7.0);
  // far beyond the bins of the search
  const auto far = pcms::test::Bind(
    *f.embedded, {1e12, 0.0, 0.0, 1e300},
    pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL, -7.0});
  CHECK(far->MissingPoints().extent(0) == 2);
}

TEST_CASE("The search of an embedded geometry sampled in batches binds as in "
          "one batch",
          "[embedding][embedded_geometry]")
{
  const std::vector<Real> points = {Annulus::Rc + 0.75,
                                    0.3,
                                    Annulus::Rc - 0.2,
                                    0.6,
                                    Annulus::Rc,
                                    0.0,
                                    5.0,
                                    5.0};
  const pcms::OutOfBoundsPolicy fill{pcms::OutOfBoundsMode::FILL, -7.0};
  const EmbeddedFixture whole;
  const auto expected = EvaluateLinearInParameters(
    whole, pcms::test::Bind(*whole.embedded, points, fill));
  const auto batch = pcms::detail::EmbeddingSampleBatch;
  pcms::detail::EmbeddingSampleBatch = 7;
  const EmbeddedFixture batched;
  pcms::detail::EmbeddingSampleBatch = batch;
  const auto bound = pcms::test::Bind(*batched.embedded, points, fill);
  CHECK(bound->MissingPoints().extent(0) == 2);
  CHECK(EvaluateLinearInParameters(batched, bound) == expected);
}

TEST_CASE("The quadrature of an embedded geometry integrates in the physical "
          "measure",
          "[embedding][embedded_geometry][quadrature]")
{
  const EmbeddedFixture f;
  const auto quadrature = pcms::MapQuadrature(
    f.embedded,
    pcms::CreateGaussQuadrature(f.embedded->GetParameterGeometry(), 4));
  CHECK(quadrature.points->NumPoints() == 32 * 32 * 9);
  CHECK(quadrature.degree == 4);
  const auto weights = Kokkos::create_mirror_view_and_copy(
    pcms::HostMemorySpace(), quadrature.weights);
  Real sum = 0;
  for (size_t i = 0; i < weights.extent(0); ++i) {
    sum += weights(i);
  }
  // the area of the sector times the R of the volume of revolution
  CHECK_THAT(sum, WithinAbs(Annulus::MomentOfR(), 1e-5));
  CHECK_THROWS(pcms::CreateMonteCarloQuadrature(f.embedded, 3));
  // the points are bound on the embedded geometry
  CHECK(quadrature.points->GetGeometry() == f.embedded);
  CHECK_THROWS(pcms::MapQuadrature(f.embedded, quadrature));
  CHECK_THROWS(pcms::MapQuadrature(
    f.grid,
    pcms::CreateGaussQuadrature(f.embedded->GetParameterGeometry(), 2)));
  // the natural quadrature of an embedded space is its space's, mapped
  CHECK(f.space->GetQuadrature().points->GetGeometry() == f.embedded);
  // the Gauss rule of an embedded geometry is the parameter rule, mapped
  const auto gauss = pcms::CreateGaussQuadrature(f.embedded, 4);
  CHECK(gauss.points->GetGeometry() == f.embedded);
  CHECK(gauss.degree == 4);
  const auto gauss_weights =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), gauss.weights);
  REQUIRE(gauss_weights.extent(0) == weights.extent(0));
  for (size_t i = 0; i < weights.extent(0); ++i) {
    CHECK(gauss_weights(i) == weights(i));
  }
}

TEST_CASE("An embedded geometry survives a singular point of the position",
          "[embedding][embedded_geometry]")
{
  // a disc of radius 1 around (2, 0) with the center a pole: rho = xi1,
  // theta = 2 pi xi2, J has the determinant 2 pi rho, zero on the edge xi1 = 0
  const auto position = [](Real xi1, Real xi2) {
    const Real theta = 2 * std::numbers::pi * xi2;
    return std::array<Real, 2>{2.0 + xi1 * std::cos(theta),
                               xi1 * std::sin(theta)};
  };
  const auto grid = pcms::test::MakeUnitSquareGrid(32);
  const auto embedded = pcms::CreateEmbeddedGeometry(
    grid, pcms::test::MakeSplinePosition(grid, position));
  // the pole and a regular point; the policy fills what is not found
  const auto bound = pcms::test::Bind(
    *embedded, {2.0, 0.0, 2.0, 0.5},
    pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL, -7.0});
  CHECK(bound->NumPoints() == 2);
  // the regular point, xi = (0.5, 0.25), is found
  const auto found = Kokkos::create_mirror_view_and_copy(
    pcms::HostMemorySpace(), bound->FoundPoints());
  bool regular_found = false;
  for (size_t i = 0; i < found.extent(0); ++i) {
    regular_found = regular_found || found(i) == 1;
  }
  CHECK(regular_found);
}

TEST_CASE("Embedded geometries refuse what they cannot do",
          "[embedding][embedded_geometry]")
{
  const EmbeddedFixture f;
  CHECK_THROWS_WITH(pcms::CreateEmbeddedGeometry(nullptr, f.position),
                    ContainsSubstring("a Function on the parameter geometry"));
  // a position on another geometry
  CHECK_THROWS_WITH(
    pcms::CreateEmbeddedGeometry(pcms::test::MakeUnitSquareGrid(4), f.position),
    ContainsSubstring("a Function on the parameter geometry"));
  // the parameter system is the position's coordinate system
  const auto plane =
    pcms::test::MakeUnitSquareGrid(4, pcms::csys::CreateCylindricalRZ());
  CHECK_THROWS_WITH(
    pcms::CreateEmbeddedGeometry(
      plane, pcms::test::MakeSplinePosition(plane, Annulus::Position)),
    ContainsSubstring("must differ"));
  CHECK_THROWS_WITH(pcms::CreateEmbeddedSpace(
                      f.embedded, pcms::CreateLagrangeSpace(
                                    pcms::test::MakeUnitSquareGrid(4), 1, 1)),
                    ContainsSubstring("embedded geometry of the space"));
  CHECK_FALSE(f.space->Supports(pcms::DifferentialOperator::Gradient));
  // Rebind locates new points
  const auto bound = pcms::test::Bind(*f.embedded, {Annulus::Rc + 0.75, 0.3});
  const auto again = f.embedded->Rebind(
    bound, pcms::test::CreateDeviceCoordinateView(
             {Annulus::Rc + 0.8, 0.2}, f.embedded->GetCoordinateSystem(), 2)
             .coordinate_view);
  CHECK(again->NumPoints() == 1);
  CHECK(again->MissingPoints().extent(0) == 0);
}

namespace
{

// The affine map x = A xi + b into Cartesian (x, y): its induced metric is
// A^T A, constant, so a P1 metric Function represents it exactly.
constexpr Real A[2][2] = {{2.0, 0.5}, {0.3, 1.5}};

std::array<Real, 2> Affine(Real xi1, Real xi2)
{
  return {1.0 + A[0][0] * xi1 + A[0][1] * xi2,
          -2.0 + A[1][0] * xi1 + A[1][1] * xi2};
}

// A^T A, scaled
std::array<Real, 4> InducedMetric(Real scale)
{
  std::array<Real, 4> g{};
  for (int a = 0; a < 2; ++a) {
    for (int b = 0; b < 2; ++b) {
      g[2 * a + b] = scale * (A[0][a] * A[0][b] + A[1][a] * A[1][b]);
    }
  }
  return g;
}

// A constant metric Function on the grid: `g` (covariant) or its inverse
// (contravariant).
std::shared_ptr<const pcms::Function<Real>> ConstantMetric(
  const std::shared_ptr<const pcms::Geometry>& grid, std::array<Real, 4> g,
  bool contravariant)
{
  const auto space = pcms::CreateLagrangeSpace(grid, 1, 4);
  const auto variance =
    contravariant ? pcms::VarianceSignature{pcms::Variance::Contravariant,
                                            pcms::Variance::Contravariant}
                  : pcms::VarianceSignature{pcms::Variance::Covariant,
                                            pcms::Variance::Covariant};
  if (contravariant) {
    const Real det = g[0] * g[3] - g[1] * g[2];
    g = {g[3] / det, -g[1] / det, -g[2] / det, g[0] / det};
  }
  auto metric =
    std::make_shared<pcms::Function<Real>>(space->CreateFunction<Real>(
      "g", {.scaling = pcms::ComponentScaling::Natural, .variance = variance}));
  const Kokkos::Array<Real, 4> values{g[0], g[1], g[2], g[3]};
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/,
                                    const pcms::AnalyticValue& v) {
                        for (int k = 0; k < 4; ++k) {
                          v(k) = values[k];
                        }
                      },
                      *metric),
                    *metric);
  return metric;
}

std::vector<Real> QuadratureWeights(
  const std::shared_ptr<const pcms::EmbeddedGeometry>& geometry)
{
  const auto weights = Kokkos::create_mirror_view_and_copy(
    pcms::HostMemorySpace(),
    pcms::MapQuadrature(geometry, pcms::CreateGaussQuadrature(
                                    geometry->GetParameterGeometry(), 2))
      .weights);
  return std::vector<Real>(weights.data(), weights.data() + weights.size());
}

} // namespace

TEST_CASE("An embedded geometry uses a given metric",
          "[embedding][embedded_geometry][metric]")
{
  const auto grid = pcms::test::MakeUnitSquareGrid(4);
  const auto position = pcms::test::MakeSplinePosition(
    grid, Affine, pcms::csys::CreateCartesian(2));
  const auto induced = pcms::CreateEmbeddedGeometry(grid, position);
  const auto induced_weights = QuadratureWeights(induced);
  Real area = 0;
  for (const Real w : induced_weights) {
    area += w;
  }
  // |det A|
  CHECK_THAT(area, WithinAbs(2.85, 1e-12));

  for (const bool contravariant : {false, true}) {
    CAPTURE(contravariant);
    // the induced metric, given, reproduces the induced weights
    const auto metric = ConstantMetric(grid, InducedMetric(1.0), contravariant);
    const auto same =
      pcms::CreateEmbeddedGeometry(grid, position, {.metric = metric});
    CHECK(same->GetMetric() == metric);
    const auto same_weights = QuadratureWeights(same);
    REQUIRE(same_weights.size() == induced_weights.size());
    for (std::size_t i = 0; i < same_weights.size(); ++i) {
      CHECK_THAT(same_weights[i], WithinAbs(induced_weights[i], 1e-12));
    }
    // another metric is the one used: four times the metric, twice the
    // lengths, four times the areas
    const auto other = pcms::CreateEmbeddedGeometry(
      grid, position,
      {.metric = ConstantMetric(grid, InducedMetric(4.0), contravariant)});
    const auto weights = QuadratureWeights(other);
    for (std::size_t i = 0; i < weights.size(); ++i) {
      CHECK_THAT(weights[i], WithinAbs(4 * induced_weights[i], 1e-12));
    }
    const auto factors =
      FactorsOnHost(*pcms::test::BindParameters(*other, {0.3, 0.6}));
    const auto expected = InducedMetric(4.0);
    for (int k = 0; k < 4; ++k) {
      CHECK_THAT(factors.metric(0, k), WithinAbs(expected[k], 1e-12));
    }
  }
  SECTION("a metric that is not one of the parameter system is refused")
  {
    const auto space = pcms::CreateLagrangeSpace(grid, 1, 4);
    const auto mixed =
      std::make_shared<pcms::Function<Real>>(space->CreateFunction<Real>(
        "g", {.scaling = pcms::ComponentScaling::Natural,
              .variance = pcms::VarianceSignature{pcms::Variance::Contravariant,
                                                  pcms::Variance::Covariant}}));
    CHECK_THROWS_WITH(
      pcms::CreateEmbeddedGeometry(grid, position, {.metric = mixed}),
      ContainsSubstring("rank 2 in the parameter system"));
    const auto other = ConstantMetric(pcms::test::MakeUnitSquareGrid(2),
                                      InducedMetric(1.0), false);
    CHECK_THROWS_WITH(
      pcms::CreateEmbeddedGeometry(grid, position, {.metric = other}),
      ContainsSubstring("rank 2 in the parameter system"));
  }
}

TEST_CASE("An embedded geometry uses a given volume factor",
          "[embedding][embedded_geometry][metric]")
{
  const auto grid = pcms::test::MakeUnitSquareGrid(4);
  const auto position = pcms::test::MakeSplinePosition(
    grid, Affine, pcms::csys::CreateCartesian(2));
  const auto scalars = pcms::CreateLagrangeSpace(grid, 1, 1);
  // the integral of 1 on the embedded geometry with `options`
  const auto area = [&](pcms::EmbeddingOptions options) {
    const auto space = pcms::CreateEmbeddedSpace(
      pcms::CreateEmbeddedGeometry(grid, position, std::move(options)),
      scalars);
    auto one = space->CreateFunction<Real>("one");
    pcms::Interpolate(
      pcms::test::AnalyticLike(
        KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return 1; }, one),
      one);
    return pcms::L2Integral(space).Apply(one);
  };
  auto volume = std::make_shared<pcms::Function<Real>>(
    scalars->CreateFunction<Real>("volume"));
  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return 3.5; }, *volume),
    *volume);
  for (const auto& metric : {std::shared_ptr<const pcms::Function<Real>>{},
                             ConstantMetric(grid, InducedMetric(4.0), true)}) {
    CAPTURE(metric != nullptr);
    CHECK(pcms::CreateEmbeddedGeometry(grid, position,
                                       {.metric = metric, .volume = volume})
            ->GetVolume() == volume);
    // 3.5 times the unit parameter area
    CHECK_THAT(area({.metric = metric, .volume = volume}),
               WithinAbs(3.5, 1e-12));
  }
  // a volume per cell: the mean of 1 + x + 2 y at the 16 cell centers
  auto cells = std::make_shared<pcms::Function<Real>>(
    pcms::CreateLagrangeSpace(grid, 0, 1)->CreateFunction<Real>("volume"));
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return 1 + x(0) + 2 * x(1);
                      },
                      *cells),
                    *cells);
  CHECK_THAT(area({.volume = cells}), WithinAbs(2.5, 1e-12));
  const auto vectors = pcms::CreateLagrangeSpace(grid, 1, 2);
  const auto vector =
    std::make_shared<pcms::Function<Real>>(vectors->CreateFunction<Real>(
      "volume", {.scaling = pcms::ComponentScaling::Natural,
                 .variance = pcms::values::Vector}));
  CHECK_THROWS_WITH(
    pcms::CreateEmbeddedGeometry(grid, position, {.volume = vector}),
    ContainsSubstring("the volume factor must be a scalar Function"));
}

TEST_CASE("An embedded surface has the area of its induced metric",
          "[embedding][embedded_geometry][metric]")
{
  // the plane x = (xi1, xi2, 0.5 xi1 + 0.25 xi2) of Cartesian (x, y, z)
  pcms::UniformGrid<2> cells;
  cells.bot_left = {0.0, 0.0};
  cells.edge_length = {1.0, 1.0};
  cells.divisions = {4, 4};
  const auto grid = pcms::uniform_grid::CreateGeometry(
    cells, pcms::csys::CreateParameterSystem("xi", 2));
  const auto position = pcms::test::MakePositionFunction(
    pcms::CreateLagrangeSpace(grid, 1, 3),
    [](const Real* xi, Real* x) {
      x[0] = xi[0];
      x[1] = xi[1];
      x[2] = 0.5 * xi[0] + 0.25 * xi[1];
    },
    pcms::csys::CreateCartesian(3));
  const auto embedded = pcms::CreateEmbeddedGeometry(grid, position);
  const auto space =
    pcms::CreateEmbeddedSpace(embedded, pcms::CreateLagrangeSpace(grid, 1, 1));
  auto one = space->CreateFunction<Real>("one");
  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return 1; }, one),
    one);
  // |(1, 0, 0.5) x (0, 1, 0.25)|
  CHECK_THAT(pcms::L2Integral(space).Apply(one),
             WithinRel(std::sqrt(1.3125), 1e-12));
  // points on the surface are found, points off it are not
  const auto bound = pcms::test::Bind(
    *embedded, {0.3, 0.6, 0.3, 0.3, 0.6, 1.0},
    pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL, -7.0});
  CHECK(bound->MissingPoints().extent(0) == 1);
  auto f = space->CreateFunction<Real>("f");
  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return x(0) + 2 * x(1); },
      f),
    f);
  const auto values = pcms::test::EvaluateToHost(
    *space->CreatePointEvaluator<Real>(bound), f, f.GetData().GetValueBasis());
  CHECK_THAT(values(0, 0), WithinAbs(1.5, 1e-10));
  CHECK(values(1, 0) == -7.0);
}

TEST_CASE("Physical components at a bind of parameter points scale by the "
          "metric diagonal",
          "[embedding][embedded_geometry][metric]")
{
  using pcms::ComponentScaling;
  const auto grid = pcms::test::MakeUnitSquareGrid(4);
  const auto embedded = pcms::CreateEmbeddedGeometry(
    grid, pcms::test::MakeSplinePosition(grid, Affine,
                                         pcms::csys::CreateCartesian(2)));
  const auto xi = grid->GetCoordinateSystem();
  const auto bound = pcms::test::BindParameters(*embedded, {0.3, 0.6});
  // sqrt(g_ii) and sqrt(g^ii) of g = A^T A
  const auto g = InducedMetric(1.0);
  const Real det = g[0] * g[3] - g[1] * g[2];
  const std::array<Real, 2> vector_factors{std::sqrt(g[0]), std::sqrt(g[3])};
  const std::array<Real, 2> covector_factors{std::sqrt(g[3] / det),
                                             std::sqrt(g[0] / det)};
  for (const bool covariant : {false, true}) {
    CAPTURE(covariant);
    const auto variance =
      covariant ? pcms::values::Covector : pcms::values::Vector;
    const auto& factors = covariant ? covector_factors : vector_factors;
    const pcms::ValueBasis natural{xi, ComponentScaling::Natural, variance};
    const pcms::ValueBasis physical{xi, ComponentScaling::Physical, variance};
    // natural (1, 1) to physical and back
    Kokkos::View<Real**, DeviceMemorySpace> values("values", 1, 2);
    Kokkos::deep_copy(values, 1.0);
    pcms::detail::ConvertValues(*bound,
                                pcms::ValueView<const Real, DeviceMemorySpace>(
                                  natural, pcms::MakeConstRank2View(values)),
                                pcms::ValueView<Real, DeviceMemorySpace>(
                                  physical, pcms::MakeRank2View(values)));
    auto host =
      Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), values);
    CHECK_THAT(host(0, 0), WithinAbs(factors[0], 1e-12));
    CHECK_THAT(host(0, 1), WithinAbs(factors[1], 1e-12));
    pcms::detail::ConvertValues(*bound,
                                pcms::ValueView<const Real, DeviceMemorySpace>(
                                  physical, pcms::MakeConstRank2View(values)),
                                pcms::ValueView<Real, DeviceMemorySpace>(
                                  natural, pcms::MakeRank2View(values)));
    Kokkos::deep_copy(host, values);
    CHECK_THAT(host(0, 0), WithinAbs(1.0, 1e-12));
    CHECK_THAT(host(0, 1), WithinAbs(1.0, 1e-12));
  }
}
