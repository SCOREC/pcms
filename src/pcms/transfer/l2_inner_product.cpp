#include "pcms/transfer/l2_inner_product.hpp"
#include "pcms/geometry/detail/quadrature.hpp"
#include "pcms/field/analytic_function.hpp"
#include "pcms/transfer/forms.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/utility/assert.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace pcms
{

namespace
{

// a - b at every point and component
Kokkos::View<Real**, DeviceMemorySpace> Difference(
  Rank2View<const Real, DeviceMemorySpace> a,
  Rank2View<const Real, DeviceMemorySpace> b)
{
  Kokkos::View<Real**, DeviceMemorySpace> d(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "l2_difference"),
    a.extent(0), a.extent(1));
  Kokkos::parallel_for(
    "pcms::L2Integral::Difference",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0},
      {static_cast<int64_t>(a.extent(0)), static_cast<int64_t>(a.extent(1))}),
    KOKKOS_LAMBDA(const int64_t p, const int64_t c) {
      d(p, c) = a(p, c) - b(p, c);
    });
  return d;
}

// the sum of the weights of `quadrature` over the ranks of its geometry
Real SumOfWeights(const Quadrature& quadrature)
{
  const auto weights = quadrature.weights;
  Real sum = 0;
  Kokkos::parallel_reduce(
    "pcms::L2Integral::Measure",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0,
                                                            weights.extent(0)),
    KOKKOS_LAMBDA(const std::size_t p, Real& partial) {
      partial += weights(p);
    },
    sum);
  pcms::detail::SumOverRanks(*quadrature.points->GetGeometry(),
                             std::span<Real>(&sum, 1));
  return sum;
}

// the exponents of the monomials of degree at most `degree` in `dimension`
// coordinates, [monomial][coordinate] in graded order, and their degrees
struct Monomials
{
  Kokkos::View<int**, HostMemorySpace> exponents;
  std::vector<int> degrees;
};

// appends the exponents of `exponent.size()` coordinates from `coordinate` on
// that sum to `remaining`, the first coordinate's highest first
void AppendExponents(int remaining, std::size_t coordinate,
                     std::vector<int>& exponent,
                     std::vector<std::vector<int>>& out)
{
  if (coordinate + 1 == exponent.size()) {
    exponent[coordinate] = remaining;
    out.push_back(exponent);
    return;
  }
  for (int e = remaining; e >= 0; --e) {
    exponent[coordinate] = e;
    AppendExponents(remaining - e, coordinate + 1, exponent, out);
  }
}

Monomials CreateMonomials(int dimension, int degree)
{
  std::vector<std::vector<int>> exponents;
  std::vector<int> exponent(dimension);
  Monomials monomials;
  for (int d = 0; d <= degree; ++d) {
    AppendExponents(d, 0, exponent, exponents);
    monomials.degrees.resize(exponents.size(), d);
  }
  monomials.exponents = Kokkos::View<int**, HostMemorySpace>(
    "pcms_monomial_exponents", exponents.size(), dimension);
  for (std::size_t k = 0; k < exponents.size(); ++k) {
    for (int d = 0; d < dimension; ++d) {
      monomials.exponents(k, d) = exponents[k][d];
    }
  }
  return monomials;
}

// v(c) = monomial c of (x - centre) / scale, or monomial `monomial` in every
// component if it is not -1. With one component per monomial, one analytic
// function evaluates every monomial at once.
struct MonomialValues
{
  Kokkos::View<const int**, Kokkos::LayoutRight, DeviceMemorySpace> exponents;
  Kokkos::Array<Real, 3> centre{};
  Real scale = 1;
  int monomial = -1;

  KOKKOS_FUNCTION void operator()(const AnalyticPoint& x,
                                  const AnalyticValue& v) const
  {
    for (std::size_t c = 0; c < v.extent(0); ++c) {
      const int k = monomial < 0 ? static_cast<int>(c) : monomial;
      Real m = 1;
      for (std::size_t d = 0; d < exponents.extent(1); ++d) {
        const Real xi = (x(d) - centre[d]) / scale;
        for (int e = 0; e < exponents(k, d); ++e) {
          m *= xi;
        }
      }
      v(c) = m;
    }
  }
};

// sums over the points p of w(p) u(p, c) g(p, j) at [j * components + c], or,
// `diagonal`, of w(p) u(p, c) g(p, c) at [c]
struct WeightedProducts
{
  using value_type = Real[];
  using size_type = std::size_t;

  size_type value_count;
  Kokkos::View<const Real*, DeviceMemorySpace> weights;
  Rank2View<const Real, DeviceMemorySpace> u;
  Rank2View<const Real, DeviceMemorySpace> g;
  bool diagonal;

  KOKKOS_FUNCTION void operator()(std::size_t p, value_type sums) const
  {
    const LO nc = u.extent(1);
    for (LO j = 0; j < (diagonal ? 1 : g.extent(1)); ++j) {
      for (LO c = 0; c < nc; ++c) {
        sums[j * nc + c] += weights(p) * u(p, c) * g(p, diagonal ? c : j);
      }
    }
  }
};

// the integrals of u(c) g(j) by the form's quadrature, [j * components + c],
// or of u(c) g(c), [c], if `diagonal`, over the ranks of its geometry
std::vector<Real> Integrals(const transfer::detail::BilinearForm& form,
                            Rank2View<const Real, DeviceMemorySpace> u,
                            Rank2View<const Real, DeviceMemorySpace> g,
                            bool diagonal = false)
{
  const auto& quadrature = form.GetQuadrature();
  const auto columns = static_cast<std::size_t>(diagonal ? 1 : g.extent(1));
  const WeightedProducts products{columns *
                                    static_cast<std::size_t>(u.extent(1)),
                                  quadrature.weights, u, g, diagonal};
  std::vector<Real> integrals(products.value_count);
  Kokkos::parallel_reduce(
    "pcms::MomentResiduals",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(
      0, quadrature.weights.extent(0)),
    products,
    Kokkos::View<Real*, HostMemorySpace, Kokkos::MemoryUnmanaged>(
      integrals.data(), integrals.size()));
  pcms::detail::SumOverRanks(*quadrature.points->GetGeometry(), integrals);
  return integrals;
}

} // namespace

class L2Integral::Form : public transfer::detail::BilinearForm
{
public:
  using BilinearForm::BilinearForm;

  // Measure(), computed on first use (not thread-safe)
  mutable std::optional<Real> measure;
};

L2Integral::L2Integral(std::shared_ptr<const FunctionSpace> space,
                       std::shared_ptr<const PointEvaluatorFactory> other,
                       std::optional<Quadrature> quadrature)
{
  if (other != nullptr && other->GetGeometry() == nullptr) {
    throw pcms_error("L2Integral: `other` must have a geometry");
  }
  auto trial = other != nullptr ? std::move(other) : space;
  form_ = std::make_unique<const Form>(
    std::move(space), std::move(trial),
    transfer::detail::FormOptions{.quadrature = std::move(quadrature),
                                  .metric = true});
}

L2Integral::~L2Integral() = default;

Real L2Integral::Apply(const Field<Real>& u) const
{
  const auto values = form_->EvaluateTest(u);
  if (values.extent(1) != 1) {
    throw pcms_error("L2Integral::Apply: only for scalar fields");
  }
  Kokkos::View<Real**, DeviceMemorySpace> ones("l2_ones", values.extent(0), 1);
  Kokkos::deep_copy(ones, 1.0);
  return form_->Contract(
    values, ValueView<const Real, DeviceMemorySpace>(values.GetBasis(),
                                                     MakeConstRank2View(ones)));
}

Real L2Integral::Inner(const Field<Real>& u, const Field<Real>& v) const
{
  return form_->Pair(u, v);
}

Real L2Integral::NormDifference(const Field<Real>& u,
                                const Field<Real>& v) const
{
  const auto uu = form_->EvaluateTest(u);
  const auto vv = form_->EvaluateTrial(v);
  pcms::detail::CheckWrittenValueBasis("L2Integral::NormDifference",
                                       uu.GetBasis(), vv.GetBasis());
  const auto difference = Difference(uu.GetValues(), vv.GetValues());
  const ValueView<const Real, DeviceMemorySpace> d(
    uu.GetBasis(), MakeConstRank2View(difference));
  return std::sqrt(form_->Contract(d, d));
}

Real L2Integral::Norm(const Field<Real>& u) const
{
  const auto values = form_->EvaluateTest(u);
  return std::sqrt(form_->Contract(values, values));
}

Real L2NormDifference(const Function<Real>& u, const Function<Real>& v)
{
  return L2Integral(u.GetSpacePtr(), v.GetSpacePtr()).NormDifference(u, v);
}

Real L2Integral::Measure() const
{
  if (!form_->measure) {
    form_->measure = SumOfWeights(form_->GetQuadrature());
  }
  return *form_->measure;
}

Real L2Integral::RMS(const Field<Real>& u, const Field<Real>& v) const
{
  return NormDifference(u, v) / std::sqrt(Measure());
}

MomentResidualValues MomentResiduals(const Function<Real>& source,
                                     const Function<Real>& target,
                                     const Moments& moments,
                                     MomentMonomials monomials)
{
  const auto& system = target.GetSpace().GetCoordinateSystem();
  if (!pcms::detail::SameCoordinateSystem(
        system, source.GetSpace().GetCoordinateSystem())) {
    throw pcms_error("MomentResiduals: the source and the target must be in "
                     "the same coordinate system");
  }
  const int components = target.GetLayout().GetNumComponents();
  if (source.GetLayout().GetNumComponents() != components) {
    throw pcms_error("MomentResiduals: the source and the target must have "
                     "the same number of components");
  }
  if (moments.degree < -1) {
    throw pcms_error("MomentResiduals: the degree must be -1 or more, not " +
                     std::to_string(moments.degree));
  }
  const int reproduced = target.GetSpace().ReproducedPolynomialDegree();
  const int degree =
    moments.degree >= 0 ? moments.degree : std::max(reproduced, 0);
  const int dim = system->Dimension();

  const transfer::detail::BilinearForm source_form(source.GetSpacePtr());
  const transfer::detail::BilinearForm target_form(target.GetSpacePtr());
  const auto u = source_form.EvaluateTest(source);
  const auto t = target_form.EvaluateTest(target);
  if (u.GetBasis() != t.GetBasis()) {
    throw pcms_error("MomentResiduals: the source and the target must have "
                     "the same value basis");
  }

  // the centroid of the target's domain and its RMS radius, from the
  // integrals of 1, x_d and x_d^2
  const auto linear = Kokkos::create_mirror_view_and_copy(
    DeviceMemorySpace{}, CreateMonomials(dim, 1).exponents);
  const auto position = CreateAnalyticFunction<Real>(
    MonomialValues{linear}, system, ValueBasis::Scalar(), dim + 1);
  const auto target_position = target_form.WithTrial(position.GetSpacePtr());
  const auto x = target_position.EvaluateTrial(position).GetValues();
  const auto sums = Integrals(target_form, x, x);
  const auto n = static_cast<std::size_t>(dim) + 1;
  MonomialValues all{{}, {}, 0.0};
  std::vector<Real> centre(static_cast<std::size_t>(dim));
  for (std::size_t d = 0; d < centre.size(); ++d) {
    centre[d] = sums[d + 1] / sums[0];
    all.centre[d] = centre[d];
    all.scale += sums[(d + 1) * n + d + 1] / sums[0] - centre[d] * centre[d];
  }
  all.scale = all.scale > 0 ? std::sqrt(all.scale) : 1.0;

  const auto set = CreateMonomials(dim, degree);
  const auto count = static_cast<int>(set.degrees.size());
  all.exponents =
    Kokkos::create_mirror_view_and_copy(DeviceMemorySpace{}, set.exponents);
  MomentResidualValues out{ValueArray<Real, HostMemorySpace>(
                             u.GetBasis(), static_cast<std::size_t>(count),
                             static_cast<std::size_t>(components)),
                           set.exponents, centre, all.scale};
  const auto residuals = out.residuals.GetValues();

  // every monomial itself, which interpolates to itself up to the reproduced
  // degree
  const auto exact =
    CreateAnalyticFunction<Real>(all, system, ValueBasis::Scalar(), count);
  const auto s = Integrals(source_form, u.GetValues(),
                           source_form.WithTrial(exact.GetSpacePtr())
                             .EvaluateTrial(exact)
                             .GetValues());
  const auto r = Integrals(target_form, t.GetValues(),
                           target_form.WithTrial(exact.GetSpacePtr())
                             .EvaluateTrial(exact)
                             .GetValues());
  for (int k = 0; k < count; ++k) {
    for (int c = 0; c < components; ++c) {
      const auto i = static_cast<std::size_t>(k) * components + c;
      residuals(k, c) = s[i] - r[i];
    }
  }
  if (monomials == MomentMonomials::Exact || degree <= reproduced) {
    return out;
  }

  // the others interpolated in the target space, in every component
  const auto source_on_target = source_form.WithTrial(target.GetSpacePtr());
  const auto target_on_target = target_form.WithTrial(target.GetSpacePtr());
  auto interpolated = target.GetSpace().CreateFunction<Real>();
  const auto space =
    CreateAnalyticSpace(system, ValueBasis::Scalar(), components);
  auto m = space->CreateFunction(all);
  const auto interpolate =
    CreateInterpolator<Real>(space, target.GetSpacePtr());
  for (int k = 0; k < count; ++k) {
    if (set.degrees[k] <= reproduced) {
      continue;
    }
    AnalyticFunctor<MonomialValues>(m).monomial = k;
    interpolate->Apply(m, interpolated);
    const auto sk =
      Integrals(source_form, u.GetValues(),
                source_on_target.EvaluateTrial(interpolated).GetValues(), true);
    const auto rk =
      Integrals(target_form, t.GetValues(),
                target_on_target.EvaluateTrial(interpolated).GetValues(), true);
    for (int c = 0; c < components; ++c) {
      residuals(k, c) = sk[c] - rk[c];
    }
  }
  return out;
}

Real MomentError(const Function<Real>& source, const Function<Real>& target,
                 const Moments& moments, MomentMonomials monomials)
{
  const auto result = MomentResiduals(source, target, moments, monomials);
  const auto residuals = result.residuals.GetValues();
  Real sum = 0;
  for (LO k = 0; k < residuals.extent(0); ++k) {
    for (LO c = 0; c < residuals.extent(1); ++c) {
      sum += residuals(k, c) * residuals(k, c);
    }
  }
  return std::sqrt(sum);
}

} // namespace pcms
