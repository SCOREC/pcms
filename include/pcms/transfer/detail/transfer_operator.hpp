// Part of pcms/transfer/transfer_operator.hpp, which includes it after
// declaring TransferOperator and before defining it.
#include "pcms/transfer/transfer_operator.hpp"
#ifndef PCMS_TRANSFER_DETAIL_TRANSFER_OPERATOR_HPP
#define PCMS_TRANSFER_DETAIL_TRANSFER_OPERATOR_HPP

#include <string>

namespace pcms::detail
{

/// @throws pcms_error if `source` or `target` has values of kind Components
template <typename T>
void RefuseComponents(const char* caller, const Field<T>& source,
                      const Field<T>& target)
{
  if (source.GetData().GetValueBasis().kind == ValueKind::Components ||
      target.GetData().GetValueBasis().kind == ValueKind::Components) {
    throw pcms_error(std::string(caller) +
                     ": values of kind Components have no transformation "
                     "law and are not transferred");
  }
}

/// @brief target = A^T source + beta target, with the checks of
///        TransferOperator::ApplyTranspose; beta == 0 does not read the
///        target
template <typename T>
void ApplyTranspose(const TransferOperator<T>& op, const Field<T>& source,
                    Field<T>& target, T beta);

} // namespace pcms::detail

#endif // PCMS_TRANSFER_DETAIL_TRANSFER_OPERATOR_HPP
