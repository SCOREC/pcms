#ifndef PCMS_TRANSFER_TRANSFER_OPERATOR_HPP
#define PCMS_TRANSFER_TRANSFER_OPERATOR_HPP

#include "pcms/field/field.hpp"
#include "pcms/field/field_metadata.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/field/preserve.hpp"
#include "pcms/utility/assert.hpp"
#include <memory>
#include <utility>
#include <vector>

namespace pcms
{

/// @brief What a transfer's result guarantees.
struct TransferProperties
{
  /// functionals the result holds to round-off
  std::vector<LinearConstraint> preserves;
  /// the result stays within the bounds of the source's coefficients
  bool bounded = false;
};

template <typename T>
class TransferOperator;
} // namespace pcms

#include "pcms/transfer/detail/transfer_operator.hpp"

namespace pcms
{

template <typename T>
class TransferOperator
{
public:
  using value_type = T;

  /// @brief Writes `source` transferred to `target`.
  /// @throws pcms_error if a field is Dual or of kind Components, the value
  ///         bases (units included) differ, or `source` and `target` share
  ///         their data
  void Apply(const Field<T>& source, Field<T>& target) const
  {
    if (&source.GetData() == &target.GetData()) {
      throw pcms_error("TransferOperator::Apply: source and target share "
                       "their data");
    }
    detail::CheckDuality(source.GetMetadata(), target.GetMetadata(), false);
    detail::RefuseComponents("TransferOperator::Apply", source, target);
    ApplyImpl(source, target);
  }

  /// @return the source the operator transfers from
  [[nodiscard]] const std::shared_ptr<const PointEvaluatorFactory>& GetSource()
    const noexcept
  {
    return source_;
  }

  /// @return the space the operator transfers into
  [[nodiscard]] const std::shared_ptr<const FunctionSpace>& GetTargetSpace()
    const noexcept
  {
    return target_space_;
  }

  /// @return what the result guarantees
  [[nodiscard]] const TransferProperties& GetProperties() const noexcept
  {
    return properties_;
  }

  /// @return whether ApplyTranspose is implemented
  [[nodiscard]] virtual bool SupportsTranspose() const noexcept
  {
    return false;
  }

  /// target = A^T source, where A is Apply: the adjoint of the linear map on
  /// the DOF vectors, <A x, y> = <x, A^T y> (coefficient dot products). Its
  /// source is data on Apply's target layout (loads, sensitivities); its
  /// target is a functional on Apply's source layout, overwritten.
  /// @throws pcms_error unless SupportsTranspose(), or if a field is
  ///         Primal or of kind Components or `source` and `target` share
  ///         their data
  void ApplyTranspose(const Field<T>& source, Field<T>& target) const
  {
    TransposeChecked(source, target, T{});
  }

  virtual ~TransferOperator() noexcept = default;

protected:
  TransferOperator(std::shared_ptr<const PointEvaluatorFactory> source,
                   std::shared_ptr<const FunctionSpace> target_space)
    : source_(std::move(source)), target_space_(std::move(target_space))
  {
  }

  void SetProperties(TransferProperties properties) noexcept
  {
    properties_ = std::move(properties);
  }

private:
  template <typename U>
  friend void detail::ApplyTranspose(const TransferOperator<U>& op,
                                     const Field<U>& source, Field<U>& target,
                                     U beta);

  void TransposeChecked(const Field<T>& source, Field<T>& target, T beta) const
  {
    if (&source.GetData() == &target.GetData()) {
      throw pcms_error("TransferOperator::ApplyTranspose: source and target "
                       "share their data");
    }
    detail::CheckDuality(source.GetMetadata(), target.GetMetadata(), true);
    detail::RefuseComponents("TransferOperator::ApplyTranspose", source,
                             target);
    ApplyTransposeImpl(source, target, beta);
  }

  virtual void ApplyImpl(const Field<T>& source, Field<T>& target) const = 0;

  /// @brief target = A^T source + beta target; beta == 0 must not read the
  ///        target
  virtual void ApplyTransposeImpl(const Field<T>& /*source*/,
                                  Field<T>& /*target*/, T /*beta*/) const
  {
    throw pcms_error("TransferOperator::ApplyTranspose: not supported by this "
                     "operator");
  }

  std::shared_ptr<const PointEvaluatorFactory> source_;
  std::shared_ptr<const FunctionSpace> target_space_;
  TransferProperties properties_;
};

template <typename T>
void detail::ApplyTranspose(const TransferOperator<T>& op,
                            const Field<T>& source, Field<T>& target, T beta)
{
  op.TransposeChecked(source, target, beta);
}

} // namespace pcms

#endif // PCMS_TRANSFER_TRANSFER_OPERATOR_HPP
