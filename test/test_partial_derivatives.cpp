#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <Kokkos_Core.hpp>
#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/function_space.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/field/layout/empty.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#include "field_test_utils.hpp"
#include <array>
#include <cstdint>
#include <cmath>
#include <numbers>
#include <vector>

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using pcms::ComponentScaling;
using pcms::DeviceMemorySpace;
using pcms::DifferentialOperator;
using pcms::LO;
using pcms::Real;
using pcms::ValueBasis;
using pcms::ValueKind;

namespace
{

using Matrix = std::array<std::array<Real, 3>, 3>;

// A vector field in physical components on (R, phi, Z), with its partial
// derivatives and its covariant derivative by hand:
//   B_R = R^2 cos phi + Z, B_phi = R Z sin phi, B_Z = R sin phi.
struct VectorField
{
  std::array<Real, 3> value;
  // d B_c / d x^d, x = (R, phi, Z)
  Matrix partial;
  // (nabla B)_cd in physical components
  Matrix covariant;

  VectorField(Real r, Real phi, Real z)
  {
    const Real c = std::cos(phi), s = std::sin(phi);
    value = {r * r * c + z, r * z * s, r * s};
    partial = {
      {{2 * r * c, -r * r * s, 1}, {z * s, r * z * c, r * s}, {s, r * c, 0}}};
    covariant = partial;
    // the phi column: (1/R) d_phi B_R - B_phi / R, (1/R) d_phi B_phi + B_R / R,
    // (1/R) d_phi B_Z
    covariant[0][1] = (partial[0][1] - value[1]) / r;
    covariant[1][1] = (partial[1][1] + value[0]) / r;
    covariant[2][1] = partial[2][1] / r;
  }
};

// A scalar f = R^3 cos phi + Z^2 R with its partial derivatives and its
// natural covariant second derivative.
struct ScalarField
{
  Real value;
  std::array<Real, 3> partial;
  Matrix second_partial;
  // (nabla nabla f)_ab = d_a d_b f - Gamma^k_ab d_k f
  Matrix second_covariant;

  ScalarField(Real r, Real phi, Real z)
  {
    const Real c = std::cos(phi), s = std::sin(phi);
    value = r * r * r * c + z * z * r;
    partial = {3 * r * r * c + z * z, -r * r * r * s, 2 * z * r};
    second_partial = {{{6 * r * c, -3 * r * r * s, 2 * z},
                       {-3 * r * r * s, -r * r * r * c, 0},
                       {2 * z, 0, 2 * r}}};
    second_covariant = second_partial;
    // Gamma^R_phiphi = -R, Gamma^phi_Rphi = 1 / R
    second_covariant[1][1] += r * partial[0];
    second_covariant[0][1] -= partial[1] / r;
    second_covariant[1][0] -= partial[1] / r;
  }
};

// The components of the vector field in `basis`: natural components are the
// physical ones times g_c, 1 / h_c for a vector, h_c for a covector, with
// h = (1, R, 1).
struct InBasis
{
  bool vector;
  bool physical;

  [[nodiscard]] Real Factor(int c, Real r) const
  {
    if (physical || c != 1) {
      return 1;
    }
    return vector ? 1 / r : r;
  }

  // d g_c / dR
  [[nodiscard]] Real FactorDerivative(int c, Real r) const
  {
    if (physical || c != 1) {
      return 0;
    }
    return vector ? -1 / (r * r) : 1;
  }

  [[nodiscard]] Real Value(const VectorField& b, int c, Real r) const
  {
    return b.value[c] * Factor(c, r);
  }

  [[nodiscard]] Real Partial(const VectorField& b, int c, int d, Real r) const
  {
    return b.partial[c][d] * Factor(c, r) +
           (d == 0 ? b.value[c] * FactorDerivative(c, r) : 0);
  }

  // physical (c, d) times h_d / h_c for a vector, h_c h_d for a covector
  [[nodiscard]] Real Covariant(const VectorField& b, int c, int d, Real r) const
  {
    const auto h = [r](int k) { return k == 1 ? r : Real(1); };
    const Real factor =
      physical ? Real(1) : (vector ? h(d) / h(c) : h(c) * h(d));
    return b.covariant[c][d] * factor;
  }
};

// The expected values of `op` of a field in `stored` at a point, flattened
// with the derivative indices last.
std::vector<Real> Expected(DifferentialOperator op, const ValueBasis& stored,
                           Real r, Real phi, Real z)
{
  std::vector<Real> out;
  if (stored.Rank() == 0) {
    const ScalarField f(r, phi, z);
    switch (op) {
      case DifferentialOperator::Value: return {f.value};
      case DifferentialOperator::PartialDerivative:
      case DifferentialOperator::CovariantDerivative:
        return {f.partial.begin(), f.partial.end()};
      default: break;
    }
    const auto& m = op == DifferentialOperator::SecondPartialDerivative
                      ? f.second_partial
                      : f.second_covariant;
    for (const auto& row : m) {
      out.insert(out.end(), row.begin(), row.end());
    }
    return out;
  }
  const VectorField b(r, phi, z);
  const InBasis in{stored.variance[0] == pcms::Variance::Contravariant,
                   stored.scaling == ComponentScaling::Physical};
  for (int c = 0; c < 3; ++c) {
    if (op == DifferentialOperator::Value) {
      out.push_back(in.Value(b, c, r));
      continue;
    }
    for (int d = 0; d < 3; ++d) {
      out.push_back(op == DifferentialOperator::PartialDerivative
                      ? in.Partial(b, c, d, r)
                      : in.Covariant(b, c, d, r));
    }
  }
  return out;
}

void CopyToDevice(const Kokkos::View<Real**, pcms::HostMemorySpace>& host,
                  pcms::Rank2View<Real, DeviceMemorySpace> out)
{
  const auto device =
    Kokkos::create_mirror_view_and_copy(DeviceMemorySpace(), host);
  using Policy =
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>;
  Kokkos::parallel_for(
    "copy",
    Policy({0, 0}, {static_cast<int64_t>(out.extent(0)),
                    static_cast<int64_t>(out.extent(1))}),
    KOKKOS_LAMBDA(const int64_t i, const int64_t c) {
      out(i, c) = device(i, c);
    });
  Kokkos::fence();
}

class Data final : public pcms::FieldData<Real>
{
public:
  explicit Data(ValueBasis basis) : basis_(std::move(basis)) {}
  pcms::FieldValueType GetValueType() const override
  {
    return pcms::detail::ValueTypeOfRank(basis_.Rank());
  }
  const ValueBasis& GetValueBasis() const override { return basis_; }

private:
  ValueBasis basis_;
};

class BoundAll final : public pcms::BoundPoints
{
public:
  BoundAll(std::shared_ptr<const pcms::Geometry> geometry,
           const pcms::BindRequest& request)
    : BoundPoints(std::move(geometry), request)
  {
  }

protected:
  void RebindImpl() override {}
};

// All of (R, phi, Z) space.
class Everywhere final : public pcms::Geometry
{
public:
  Everywhere() : system_(pcms::csys::CreateCylindricalRThetaZ()) {}
  const std::shared_ptr<const pcms::CoordinateSystem>& GetCoordinateSystem()
    const noexcept override
  {
    return system_;
  }

protected:
  Real DomainStart(int) const override { return -std::numbers::pi; }

  std::shared_ptr<pcms::BoundPoints> BindImpl(
    const pcms::BindRequest& request) const override
  {
    return std::make_shared<BoundAll>(shared_from_this(), request);
  }

private:
  std::shared_ptr<const pcms::CoordinateSystem> system_;
};

// Writes Expected(op, ...) at the located points.
class AnalyticEvaluator final : public pcms::PointEvaluator<Real>
{
public:
  AnalyticEvaluator(std::shared_ptr<const pcms::BoundPoints> bound,
                    DifferentialOperator op,
                    std::shared_ptr<const pcms::FieldLayout> layout)
    : PointEvaluator(std::move(bound), op, std::move(layout))
  {
  }

  void EvaluateImpl(
    const pcms::Field<Real>& field,
    pcms::ValueView<Real, DeviceMemorySpace> values) const override
  {
    const auto points =
      pcms::test::CopyCoordinatesToHost(Bound().LocatedPoints().GetValues());
    const auto out = values.GetValues();
    Kokkos::View<Real**, pcms::HostMemorySpace> host("analytic", out.extent(0),
                                                     out.extent(1));
    for (std::size_t p = 0; p < points.extent(0); ++p) {
      const auto expected =
        Expected(Operator(), field.GetData().GetValueBasis(), points(p, 0),
                 points(p, 1), points(p, 2));
      for (std::size_t c = 0; c < expected.size(); ++c) {
        host(p, c) = expected[c];
      }
    }
    CopyToDevice(host, out);
  }
};

// Evaluates the values and the derivatives of one family.
class AnalyticFactory final : public pcms::PointEvaluatorFactory
{
public:
  AnalyticFactory(std::shared_ptr<const pcms::Geometry> geometry,
                  std::shared_ptr<const pcms::FieldLayout> layout, bool partial)
    : geometry_(std::move(geometry)),
      layout_(std::move(layout)),
      partial_(partial)
  {
  }
  std::shared_ptr<const pcms::Geometry> GetGeometry() const noexcept override
  {
    return geometry_;
  }
  bool Supports(DifferentialOperator op) const noexcept override
  {
    if (op == DifferentialOperator::Value) {
      return true;
    }
    return partial_ ? op == DifferentialOperator::PartialDerivative ||
                        op == DifferentialOperator::SecondPartialDerivative
                    : op == DifferentialOperator::CovariantDerivative ||
                        op == DifferentialOperator::SecondCovariantDerivative;
  }

protected:
  pcms::PointEvaluatorVariant CreatePointEvaluatorImpl(
    pcms::Type, std::shared_ptr<const pcms::BoundPoints> bound,
    DifferentialOperator op) const override
  {
    return std::unique_ptr<pcms::PointEvaluator<Real>>(
      std::make_unique<AnalyticEvaluator>(std::move(bound), op, layout_));
  }

private:
  std::shared_ptr<const pcms::Geometry> geometry_;
  std::shared_ptr<const pcms::FieldLayout> layout_;
  bool partial_;
};

class AnalyticSpace final : public pcms::FunctionSpace
{
public:
  using pcms::FunctionSpace::FunctionSpace;
};

std::shared_ptr<const pcms::FunctionSpace> MakeAnalyticSpace(int components,
                                                             bool partial)
{
  const auto geometry = std::make_shared<Everywhere>();
  const auto layout = std::make_shared<pcms::field::EmptyFieldLayout>(
    geometry->GetCoordinateSystem(), components);
  return std::make_shared<AnalyticSpace>(
    layout, std::make_shared<AnalyticFactory>(geometry, layout, partial),
    geometry);
}

const std::vector<Real> Points{2.0, 0.3, 1.0, 1.5, -1.2, -0.5, 3.0, 2.5, 0.25};

// Evaluates `op` of `f` at Points and checks it against Expected.
void CheckOperator(const pcms::FunctionSpace& space,
                   const pcms::Function<Real>& f, DifferentialOperator op)
{
  CAPTURE(ToString(op));
  REQUIRE(space.Supports(op));
  const auto bound = pcms::test::Bind(*space.GetGeometry(), Points);
  const auto evaluator = space.CreatePointEvaluator<Real>(bound, op);
  const ValueBasis& stored = f.GetData().GetValueBasis();
  const ValueBasis basis = evaluator->OutputBasis(f);
  const bool partial = op == DifferentialOperator::PartialDerivative ||
                       op == DifferentialOperator::SecondPartialDerivative;
  CHECK(basis.kind == (partial ? ValueKind::Components : ValueKind::Tensor));
  const auto values = pcms::test::EvaluateToHost(*evaluator, f, basis,
                                                 basis.ComponentsPerValue());
  for (std::size_t p = 0; p < values.extent(0); ++p) {
    const auto expected =
      Expected(op, stored, Points[3 * p], Points[3 * p + 1], Points[3 * p + 2]);
    REQUIRE(expected.size() == values.extent(1));
    for (std::size_t c = 0; c < expected.size(); ++c) {
      CAPTURE(p, c);
      CHECK_THAT(values(p, c), WithinAbs(expected[c], pcms::test::EvalTol));
    }
  }
}

} // namespace

TEST_CASE("Partial and covariant derivatives of a cylindrical vector convert "
          "into each other",
          "[derivative][partial]")
{
  const auto cyl = pcms::csys::CreateCylindricalRThetaZ();
  const bool native_partial = GENERATE(true, false);
  const auto variance = GENERATE(pcms::values::Vector, pcms::values::Covector);
  const auto scaling =
    GENERATE(ComponentScaling::Physical, ComponentScaling::Natural);
  CAPTURE(native_partial, variance == pcms::values::Vector,
          scaling == ComponentScaling::Physical);
  const auto space = MakeAnalyticSpace(3, native_partial);
  const ValueBasis stored{cyl, scaling, variance};
  const auto f =
    space->CreateFunction<Real>({.name = "B"}, std::make_unique<Data>(stored));
  CheckOperator(*space, f, DifferentialOperator::PartialDerivative);
  CheckOperator(*space, f, DifferentialOperator::CovariantDerivative);

  const auto bound = pcms::test::Bind(*space->GetGeometry(), Points);
  const auto partial = space->CreatePointEvaluator<Real>(
    bound, DifferentialOperator::PartialDerivative);
  const ValueBasis basis = partial->OutputBasis(f);
  CHECK(basis.Rank() == 2);
  CHECK(basis.scaling == scaling);
  CHECK(pcms::detail::SameCoordinateSystem(basis.system, cyl));
  CHECK(basis.units == std::nullopt);
  const auto covariant = space->CreatePointEvaluator<Real>(
    bound, DifferentialOperator::CovariantDerivative);
  CHECK(covariant->OutputBasis(f).scaling == scaling);
  // a second derivative of a vector has rank 3
  const auto second = native_partial
                        ? DifferentialOperator::SecondCovariantDerivative
                        : DifferentialOperator::SecondPartialDerivative;
  REQUIRE(space->Supports(second));
  CHECK_THROWS_WITH(
    space->CreatePointEvaluator<Real>(bound, second)->OutputBasis(f),
    ContainsSubstring("above the supported 2"));
}

TEST_CASE("Scalar derivatives: the families differ by the Christoffel terms "
          "at second order",
          "[derivative][partial]")
{
  const bool native_partial = GENERATE(true, false);
  CAPTURE(native_partial);
  const auto space = MakeAnalyticSpace(1, native_partial);
  const auto f = space->CreateFunction<Real>(
    {.name = "f"}, std::make_unique<Data>(ValueBasis{}));
  for (const auto op : {DifferentialOperator::PartialDerivative,
                        DifferentialOperator::CovariantDerivative,
                        DifferentialOperator::SecondPartialDerivative,
                        DifferentialOperator::SecondCovariantDerivative}) {
    CheckOperator(*space, f, op);
  }
  // h_phiphi = f_phiphi / R^2 + f_R / R in physical components
  const auto bound = pcms::test::Bind(*space->GetGeometry(), {2.0, 0.3, 1.0});
  const auto hessian = space->CreatePointEvaluator<Real>(
    bound, DifferentialOperator::SecondCovariantDerivative);
  const ValueBasis basis = hessian->OutputBasis(f);
  CHECK(basis.scaling == ComponentScaling::Natural);
  CHECK(basis.variance == pcms::VarianceSignature{pcms::Variance::Covariant,
                                                  pcms::Variance::Covariant});
  const auto h = pcms::test::EvaluateToHost(*hessian, f, basis, 9);
  const ScalarField expected(2.0, 0.3, 1.0);
  CHECK_THAT(h(0, 4) / 4.0, WithinAbs(expected.second_partial[1][1] / 4.0 +
                                        expected.partial[0] / 2.0,
                                      pcms::test::EvalTol));
}

TEST_CASE("A uniform grid evaluates the partial derivatives; the covariant "
          "derivative of a cylindrical vector adds the connection",
          "[derivative][partial]")
{
  pcms::UniformGrid<3> grid;
  grid.bot_left = {1.0, 0.0, -1.0};
  grid.edge_length = {1.0, 1.0, 2.0};
  grid.divisions = {4, 4, 4};
  const auto cyl = pcms::csys::CreateCylindricalRThetaZ();
  const auto space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(grid, cyl), 1, 3);
  // linear in (R, phi, Z), so the multilinear interpolation is exact
  constexpr Real A[3][4] = {
    {1.0, 0.5, 0.3, -0.2}, {2.0, -0.4, 0.7, 0.1}, {0.5, 0.2, -0.6, 0.3}};
  auto b = space->CreateFunction<Real>("B", ValueBasis::PhysicalVector(cyl));
  const auto linear =
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x, const pcms::AnalyticValue& v)
  {
    for (int c = 0; c < 3; ++c) {
      v(c) = A[c][0] + A[c][1] * x(0) + A[c][2] * x(1) + A[c][3] * x(2);
    }
  };
  pcms::Interpolate(linear, b);
  const Real r = 1.4, phi = 0.35, z = 0.2;
  const auto bound = pcms::test::Bind(*space->GetGeometry(), {r, phi, z});
  const auto partial = space->CreatePointEvaluator<Real>(
    bound, DifferentialOperator::PartialDerivative);
  const auto covariant = space->CreatePointEvaluator<Real>(
    bound, DifferentialOperator::CovariantDerivative);
  const auto dp =
    pcms::test::EvaluateToHost(*partial, b, partial->OutputBasis(b), 9);
  const auto dc =
    pcms::test::EvaluateToHost(*covariant, b, covariant->OutputBasis(b), 9);
  std::array<Real, 3> value{};
  for (int c = 0; c < 3; ++c) {
    value[c] = A[c][0] + A[c][1] * r + A[c][2] * phi + A[c][3] * z;
  }
  for (int c = 0; c < 3; ++c) {
    for (int d = 0; d < 3; ++d) {
      CAPTURE(c, d);
      CHECK_THAT(dp(0, 3 * c + d), WithinAbs(A[c][d + 1], pcms::test::EvalTol));
    }
  }
  CHECK_THAT(dc(0, 0), WithinAbs(A[0][1], pcms::test::EvalTol));
  CHECK_THAT(dc(0, 1),
             WithinAbs((A[0][2] - value[1]) / r, pcms::test::EvalTol));
  CHECK_THAT(dc(0, 4),
             WithinAbs((A[1][2] + value[0]) / r, pcms::test::EvalTol));
  CHECK_THAT(dc(0, 7), WithinAbs(A[2][2] / r, pcms::test::EvalTol));
  CHECK_THAT(dc(0, 5), WithinAbs(A[1][3], pcms::test::EvalTol));
}

TEST_CASE("Cartesian partial and covariant derivatives have the same numbers",
          "[derivative][partial]")
{
  pcms::UniformGrid<2> grid;
  grid.bot_left = {0.0, -1.0};
  grid.edge_length = {2.0, 2.0};
  grid.divisions = {8, 8};
  const auto space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(grid, pcms::csys::CreateCartesian(2)), 1,
    2);
  auto v = space->CreateFunction<Real>("v", ValueBasis::PhysicalVector());
  const auto linear = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x,
                                    const pcms::AnalyticValue& value)
  {
    value(0) = 2.0 * x(0) - x(1);
    value(1) = 0.5 * x(0) + 3.0 * x(1);
  };
  pcms::Interpolate(linear, v);
  REQUIRE(space->Supports(DifferentialOperator::PartialDerivative));
  REQUIRE(space->Supports(DifferentialOperator::CovariantDerivative));
  REQUIRE_FALSE(space->Supports(DifferentialOperator::SecondPartialDerivative));
  const auto bound = pcms::test::Bind(*space->GetGeometry(), {0.3, 0.4});
  const auto partial = space->CreatePointEvaluator<Real>(
    bound, DifferentialOperator::PartialDerivative);
  const auto covariant = space->CreatePointEvaluator<Real>(
    bound, DifferentialOperator::CovariantDerivative);
  const ValueBasis partial_basis = partial->OutputBasis(v);
  const ValueBasis covariant_basis = covariant->OutputBasis(v);
  CHECK(partial_basis.kind == ValueKind::Components);
  CHECK(covariant_basis.kind == ValueKind::Tensor);
  CHECK(partial_basis != covariant_basis);
  const auto dp = pcms::test::EvaluateToHost(*partial, v, partial_basis, 4);
  const auto dc = pcms::test::EvaluateToHost(*covariant, v, covariant_basis, 4);
  const std::array<Real, 4> expected{2.0, -1.0, 0.5, 3.0};
  for (int k = 0; k < 4; ++k) {
    CHECK_THAT(dp(0, k), WithinAbs(expected[k], pcms::test::EvalTol));
    CHECK_THAT(dc(0, k), WithinAbs(expected[k], pcms::test::EvalTol));
  }
}

TEST_CASE("Values of kind Components are never converted",
          "[derivative][components]")
{
  const auto cyl = pcms::csys::CreateCylindricalRThetaZ();
  const ValueBasis components{.system = cyl,
                              .scaling = ComponentScaling::Natural,
                              .variance = pcms::values::Vector,
                              .kind = ValueKind::Components};
  // the variance gives only the rank
  ValueBasis other = components;
  other.variance = pcms::values::Covector;
  CHECK(components == other);
  other.scaling = ComponentScaling::Physical;
  CHECK(components != other);
  ValueBasis tensor = components;
  tensor.kind = ValueKind::Tensor;
  CHECK(components != tensor);
  Kokkos::View<Real**, DeviceMemorySpace> one("one", 1, 1);
  CHECK_THROWS_WITH(
    (pcms::ValueView<Real, DeviceMemorySpace>(
      ValueBasis{.kind = ValueKind::Components}, pcms::MakeRank2View(one))),
    ContainsSubstring("rank of at least 1"));

  // the partials of a natural vector in another scaling or as a tensor
  const auto space = MakeAnalyticSpace(3, true);
  const auto f = space->CreateFunction<Real>(
    {.name = "B"}, std::make_unique<Data>(ValueBasis::NaturalVector(cyl)));
  const auto bound = pcms::test::Bind(*space->GetGeometry(), {2.0, 0.3, 1.0});
  const auto partial = space->CreatePointEvaluator<Real>(
    bound, DifferentialOperator::PartialDerivative);
  ValueBasis physical = partial->OutputBasis(f);
  REQUIRE(physical.kind == ValueKind::Components);
  REQUIRE_NOTHROW(static_cast<void>(partial->EvaluateInBasis(f, physical)));
  physical.scaling = ComponentScaling::Physical;
  CHECK_THROWS_WITH(static_cast<void>(partial->EvaluateInBasis(f, physical)),
                    ContainsSubstring("never converted"));
  physical.kind = ValueKind::Tensor;
  CHECK_THROWS_WITH(static_cast<void>(partial->EvaluateInBasis(f, physical)),
                    ContainsSubstring("never converted"));
}

TEST_CASE("Transfers refuse values of kind Components",
          "[derivative][components]")
{
  pcms::UniformGrid<2> grid;
  grid.bot_left = {0.0, 0.0};
  grid.edge_length = {1.0, 1.0};
  grid.divisions = {4, 4};
  const auto space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(grid, pcms::csys::CreateCartesian(2)), 1,
    2);
  const ValueBasis components{.scaling = ComponentScaling::Natural,
                              .variance = pcms::values::Vector,
                              .kind = ValueKind::Components};
  const auto source = space->CreateFunction<Real>("d", components);
  auto target = space->CreateFunction<Real>("e", components);
  CHECK_THROWS_WITH(
    pcms::CreateInterpolator<Real>(space, space)->Apply(source, target),
    ContainsSubstring("values of kind Components have no transformation law "
                      "and are not transferred"));
}
