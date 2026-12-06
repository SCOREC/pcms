#include "pcms/transfer/l2_inner_product.hpp"
#include "pcms/geometry/detail/quadrature.hpp"
#include "pcms/transfer/forms.hpp"
#include "pcms/utility/assert.hpp"
#include <array>
#include <cmath>
#include <cstdint>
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

// the monomials of degree at most `degree` in `dimension` coordinates, each
// the product of two coordinates, -1 standing for 1
std::vector<std::array<int, 2>> Monomials(int dimension, int degree)
{
  if (degree < 0 || degree > 2) {
    throw pcms_error("MomentError: the degree must be 0, 1 or 2, not " +
                     std::to_string(degree));
  }
  std::vector<std::array<int, 2>> monomials{{-1, -1}};
  for (int i = 0; degree >= 1 && i < dimension; ++i) {
    monomials.push_back({-1, i});
  }
  for (int i = 0; degree >= 2 && i < dimension; ++i) {
    for (int j = i; j < dimension; ++j) {
      monomials.push_back({i, j});
    }
  }
  return monomials;
}

// the integral of each component of `u` times each monomial, by the
// quadrature of its space, over the ranks of its geometry;
// [component * monomials + monomial]
std::vector<Real> Moments(const Function<Real>& u,
                          const std::vector<std::array<int, 2>>& monomials)
{
  const transfer::detail::BilinearForm form(u.GetSpacePtr());
  const auto values = form.EvaluateTest(u).GetValues();
  const auto& quadrature = form.GetQuadrature();
  const auto weights = quadrature.weights;
  const auto x = quadrature.points->LocatedPoints().GetValues();
  const auto num_components = static_cast<int>(values.extent(1));
  std::vector<Real> moments;
  moments.reserve(num_components * monomials.size());
  for (int c = 0; c < num_components; ++c) {
    for (const auto& monomial : monomials) {
      const int a = monomial[0];
      const int b = monomial[1];
      Real sum = 0;
      Kokkos::parallel_reduce(
        "pcms::MomentError",
        Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(
          0, weights.extent(0)),
        KOKKOS_LAMBDA(const std::size_t p, Real& partial) {
          const Real m = (a < 0 ? 1.0 : x(p, a)) * (b < 0 ? 1.0 : x(p, b));
          partial += weights(p) * values(p, c) * m;
        },
        sum);
      moments.push_back(sum);
    }
  }
  pcms::detail::SumOverRanks(*quadrature.points->GetGeometry(), moments);
  return moments;
}

} // namespace

class L2Integral::Form : public transfer::detail::BilinearForm
{
public:
  using BilinearForm::BilinearForm;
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
  return SumOfWeights(form_->GetQuadrature());
}

Real L2Integral::RMS(const Field<Real>& u, const Field<Real>& v) const
{
  return Distance(u, v) / std::sqrt(Measure());
}

Real MomentError(const Function<Real>& source, const Function<Real>& target,
                 int degree)
{
  const auto& system = source.GetSpace().GetCoordinateSystem();
  if (!pcms::detail::SameCoordinateSystem(
        system, target.GetSpace().GetCoordinateSystem())) {
    throw pcms_error("MomentError: the source and the target must be in the "
                     "same coordinate system");
  }
  if (source.GetLayout().GetNumComponents() !=
      target.GetLayout().GetNumComponents()) {
    throw pcms_error("MomentError: the source and the target must have the "
                     "same number of components");
  }
  const auto monomials = Monomials(system->Dimension(), degree);
  const auto source_moments = Moments(source, monomials);
  const auto target_moments = Moments(target, monomials);
  Real sum = 0;
  for (std::size_t i = 0; i < source_moments.size(); ++i) {
    const Real d = source_moments[i] - target_moments[i];
    sum += d * d;
  }
  return std::sqrt(sum);
}

} // namespace pcms
