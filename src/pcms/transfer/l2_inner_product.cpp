#include "pcms/transfer/l2_inner_product.hpp"
#include "pcms/geometry/detail/quadrature.hpp"
#include "pcms/field/analytic_function.hpp"
#include "pcms/transfer/forms.hpp"
#include "pcms/transfer/galerkin_projection.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/transfer/moments.hpp"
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

using transfer::detail::CreateMonomials;
using transfer::detail::Integrals;
using transfer::detail::MonomialValues;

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
  if (!quadrature && space->ReproducedPolynomialDegree() >= 0) {
    quadrature = transfer::detail::GaussOfDegree(
      *space, transfer::detail::ProductDegree(*trial, *space));
  }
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

  const auto set = CreateMonomials(dim, degree);
  const auto count = static_cast<int>(set.degrees.size());
  const MonomialValues all{
    Kokkos::create_mirror_view_and_copy(DeviceMemorySpace{}, set.exponents)};
  MomentResidualValues out{ValueArray<Real, HostMemorySpace>(
                             u.GetBasis(), static_cast<std::size_t>(count),
                             static_cast<std::size_t>(components)),
                           set.exponents};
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
