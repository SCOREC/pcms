// Part of pcms/field/point_evaluator_factory.hpp, which includes it after
// declaring PointEvaluatorFactory.
#include "pcms/field/point_evaluator_factory.hpp"
#ifndef PCMS_FIELD_DETAIL_DISTRIBUTED_POINT_EVALUATOR_HPP
#define PCMS_FIELD_DETAIL_DISTRIBUTED_POINT_EVALUATOR_HPP

#include "pcms/field/differential_operator.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/geometry/bound_points.hpp"
#include "pcms/utility/types.hpp"
#include <memory>
#include <optional>

namespace pcms::detail
{

/// @return the evaluator of `factory` at bound points routed over ranks, or
///         none if `bound` is not routed on `factory`'s geometry
[[nodiscard]] std::optional<PointEvaluatorVariant>
CreateDistributedPointEvaluator(const PointEvaluatorFactory& factory,
                                Type value_type,
                                const std::shared_ptr<const BoundPoints>& bound,
                                DifferentialOperator op);

} // namespace pcms::detail

#endif // PCMS_FIELD_DETAIL_DISTRIBUTED_POINT_EVALUATOR_HPP
