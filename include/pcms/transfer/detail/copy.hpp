#ifndef PCMS_TRANSFER_DETAIL_COPY_HPP
#define PCMS_TRANSFER_DETAIL_COPY_HPP

#include "pcms/field/field.hpp"
#include "pcms/field/detail/field_ops.hpp"
#include "pcms/field/field_data.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/detail/value_transform.hpp"
#include "pcms/transfer/transfer_operator.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/profile.hpp"
#include "pcms/utility/types.hpp"
#include <memory>
#include <optional>
#include <type_traits>
#include <utility>

namespace pcms::detail
{

template <typename T>
void CheckCopyCompatible(const Field<T>& source, const Field<T>& target)
{
  if (&source.GetLayout() != &target.GetLayout()) {
    throw pcms_error("Copy: source and target layouts differ");
  }
  const auto& sd = source.GetData();
  const auto& td = target.GetData();
  if (sd.GetValueType() != td.GetValueType() ||
      sd.GetValueBasis() != td.GetValueBasis()) {
    throw pcms_error(
      "Copy: source and target value type/basis differ" +
      detail::UnitsMismatch(sd.GetValueBasis(), td.GetValueBasis()));
  }
}

// Copies DOF values between fields of spaces with the same layout. Create it
// with CreateCopy (pcms/transfer/copy.hpp).
template <typename T>
class Copy : public TransferOperator<T>
{
public:
  /// @throws pcms_error if a space is null or the spaces have different
  ///         layouts
  Copy(const std::shared_ptr<const FunctionSpace>& source_space,
       std::shared_ptr<const FunctionSpace> target_space)
    : TransferOperator<T>(source_space, std::move(target_space))
  {
    const auto& target = this->GetTargetSpace();
    if (source_space == nullptr || target == nullptr) {
      throw pcms_error("Copy: the function spaces must not be null");
    }
    if (source_space->GetLayout().get() != target->GetLayout().get()) {
      throw pcms_error("Copy: source and target function spaces have "
                       "different layouts");
    }
    TransferProperties properties{.bounded = true};
    if (source_space == target) {
      properties.preserves.emplace_back(Moments{});
    }
    this->SetProperties(std::move(properties));
  }

private:
  void ApplyImpl(const Field<T>& source, Field<T>& target) const override
  {
    PCMS_FUNCTION_TIMER;
    if constexpr (std::is_same_v<T, Real>) {
      const auto& stored = source.GetData().GetValueBasis();
      const auto& declared = target.GetData().GetValueBasis();
      if (stored != declared) {
        detail::CheckSameLayout(source, target, "Copy");
        Convert(source.GetDOFHolderData(), declared);
        target.SetDOFHolderData(ValueView<const Real, DeviceMemorySpace>(
          declared, MakeConstRank2View(converted_)));
        return;
      }
    }
    detail::CheckCopyCompatible(source, target);
    target.SetDOFHolderData(source.GetDOFHolderData());
  }

  // `values` re-expressed in `declared` at the DOF holders, into converted_
  void Convert(ValueView<const Real, DeviceMemorySpace> values,
               const ValueBasis& declared) const
  {
    const auto coords =
      this->GetTargetSpace()->GetLayout()->GetDOFHolderCoordinates();
    const auto plan = detail::PlanConversion(
      values.GetBasis(), declared, *coords.GetCoordinateSystem(), nullptr);
    MetricFactors metric;
    if (!plan.Identity()) {
      if (metric_ == nullptr) {
        metric_ = coords.GetCoordinateSystem()->Bind(coords.GetValues());
        factors_ = detail::ComputeMetricFactors(metric_->Metric());
      }
      metric = factors_;
    }
    if (converted_.extent(0) != values.extent(0) ||
        converted_.extent(1) != values.extent(1)) {
      converted_ = Kokkos::View<Real**, DeviceMemorySpace>(
        Kokkos::view_alloc(Kokkos::WithoutInitializing, "copy_converted"),
        values.extent(0), values.extent(1));
    }
    detail::ApplyConversion(plan, {}, {}, metric, metric, std::nullopt,
                            values.GetValues(), MakeRank2View(converted_),
                            false);
  }

  // the metric at the DOF holders, computed on first use
  mutable std::unique_ptr<BoundCoordinateSystem> metric_;
  mutable MetricFactors factors_;
  // the converted values, reused across calls
  mutable Kokkos::View<Real**, DeviceMemorySpace> converted_;
};

} // namespace pcms::detail

#endif // PCMS_TRANSFER_DETAIL_COPY_HPP
