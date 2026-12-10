#ifndef PCMS_FIELD_DERIVATIVE_FAMILIES_HPP
#define PCMS_FIELD_DERIVATIVE_FAMILIES_HPP

#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/utility/types.hpp"
#include <memory>

namespace pcms::detail
{

/// @return whether `op`, a covariant or partial derivative, is derived from
///         the operators `source` evaluates: those of the same order of the
///         other family, with the values for a first derivative and a first
///         derivative for a second
[[nodiscard]] bool DerivesOperator(const PointEvaluatorFactory& source,
                                   DifferentialOperator op) noexcept;

/// @brief An evaluator of `op` that converts the evaluators of `source` for
///        the other derivative family by the connection of the coordinate
///        system of the geometry that located the points.
/// @throws pcms_error unless DerivesOperator(*source, op)
[[nodiscard]] std::unique_ptr<PointEvaluator<Real>> CreateDerivedEvaluator(
  std::shared_ptr<const PointEvaluatorFactory> source,
  std::shared_ptr<const BoundPoints> bound, DifferentialOperator op);

} // namespace pcms::detail

#endif // PCMS_FIELD_DERIVATIVE_FAMILIES_HPP
