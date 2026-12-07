#include "pcms/transfer/l2_inner_product.hpp"
#include "pcms/transfer/forms.hpp"
#include "pcms/utility/assert.hpp"
#include <cmath>
#include <cstdint>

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

} // namespace pcms
