#ifndef PCMS_FIELD_DETAIL_POINT_EVALUATOR_HPP
#define PCMS_FIELD_DETAIL_POINT_EVALUATOR_HPP

#include <Kokkos_Core.hpp>
#include "pcms/field/differential_operator.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <memory>
#include <string>

namespace pcms::detail
{

/// @brief Sets every column of the listed rows of `values` to `value`.
/// @param values output view
/// @param rows indices of the rows to set
/// @param value value to write
template <typename T, typename LayoutPolicy>
void FillRows(Rank2View<T, DeviceMemorySpace, LayoutPolicy> values,
              Kokkos::View<const LO*, DeviceMemorySpace> rows, T value)
{
  const auto num_cols = static_cast<int>(values.extent(1));
  const auto fill = KOKKOS_LAMBDA(const LO k)
  {
    for (int c = 0; c < num_cols; ++c) {
      values(rows(k), c) = value;
    }
  };
  detail::ForEach("PointEvaluator::FillRows", static_cast<LO>(rows.extent(0)),
                  fill);
}

/// @return the basis of `op` applied to values stored in `stored`, with the
///         derivatives along the coordinates of `system`
/// @throws pcms_error if `op` is not implemented for `stored`
[[nodiscard]] inline ValueBasis DerivativeBasis(
  DifferentialOperator op, const ValueBasis& stored,
  const std::shared_ptr<const CoordinateSystem>& system)
{
  switch (op) {
    case DifferentialOperator::Value: return stored;
    case DifferentialOperator::CovariantDerivative:
      return CovariantDerivativeBasis(stored, system);
    case DifferentialOperator::SecondCovariantDerivative:
      return CovariantDerivativeBasis(CovariantDerivativeBasis(stored, system),
                                      system);
    case DifferentialOperator::PartialDerivative:
      return PartialDerivativeBasis(stored, system);
    case DifferentialOperator::SecondPartialDerivative:
      return PartialDerivativeBasis(PartialDerivativeBasis(stored, system),
                                    system);
    default: break;
  }
  throw pcms_error(std::string("PointEvaluator::OutputBasis: ") +
                   std::string(ToString(op)) + " is not implemented");
}

} // namespace pcms::detail

#endif // PCMS_FIELD_DETAIL_POINT_EVALUATOR_HPP
