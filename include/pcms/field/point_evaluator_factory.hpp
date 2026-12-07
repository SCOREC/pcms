#ifndef PCMS_FIELD_POINT_EVALUATOR_FACTORY_HPP
#define PCMS_FIELD_POINT_EVALUATOR_FACTORY_HPP

#include "pcms/field/differential_operator.hpp"
#include "pcms/field/field_factory.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/geometry/bound_points.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/types.hpp"
#include <algorithm>
#include <initializer_list>
#include <memory>
#include <set>
#include <string>
#include <variant>

namespace pcms
{
class PointEvaluatorFactory;
} // namespace pcms

#include "pcms/field/detail/distributed_point_evaluator.hpp"

namespace pcms
{

/// @brief Source of point evaluators: an evaluator source on a geometry.
///
/// The geometry's Bind computes the per-point data for a set of query points
/// once; CreatePointEvaluator creates evaluators of any value type and
/// supported operator from the result.
class PointEvaluatorFactory
{
public:
  /// @return the geometry whose BoundPoints this source accepts
  [[nodiscard]] virtual std::shared_ptr<const Geometry> GetGeometry()
    const noexcept = 0;

  /// @return whether CreatePointEvaluator accepts `op`
  [[nodiscard]] virtual bool Supports(
    DifferentialOperator op) const noexcept = 0;

  /// @return whether a DOF is the value of the function at its DOF holder
  [[nodiscard]] virtual bool HasNodalDOFs() const noexcept { return false; }

  /// @return the highest total degree of the polynomials the basis
  ///         reproduces, or -1 if unknown
  [[nodiscard]] virtual int ReproducedPolynomialDegree() const noexcept
  {
    return -1;
  }

  /// @brief Creates an evaluator at the points of a BoundPoints.
  ///
  /// The evaluator evaluates at the points located on this source's geometry
  /// and re-expresses the values through the maps above it.
  /// @tparam T field value type
  /// @param bound a BoundPoints of this source's geometry or of a geometry
  ///        over it; BoundPoints of other geometries are refused, even on the
  ///        same mesh
  /// @param op the operator the evaluator applies
  /// @return evaluator that writes OutputBasis of the field's stored basis
  /// @throws pcms_error if the source has no geometry (it does not evaluate
  ///         at points), `bound` is null or belongs to another geometry, or
  ///         the source does not support `op`
  template <typename T>
  [[nodiscard]] std::unique_ptr<PointEvaluator<T>> CreatePointEvaluator(
    std::shared_ptr<const BoundPoints> bound,
    DifferentialOperator op = DifferentialOperator::Value) const;

  virtual ~PointEvaluatorFactory() noexcept = default;

protected:
  /// @brief Creates an evaluator from a BoundPoints.
  /// @param value_type field value type
  /// @param bound BoundPoints of GetGeometry()
  /// @param op the operator the evaluator applies; Supports(op) is true
  /// @return evaluator for `value_type`
  /// @throws pcms_error for an unsupported value type
  virtual PointEvaluatorVariant CreatePointEvaluatorImpl(
    Type value_type, std::shared_ptr<const BoundPoints> bound,
    DifferentialOperator op) const = 0;
};

template <typename T>
std::unique_ptr<PointEvaluator<T>> PointEvaluatorFactory::CreatePointEvaluator(
  std::shared_ptr<const BoundPoints> bound, DifferentialOperator op) const
{
  static_assert(detail::is_supported_field_type_v<T>,
                "T is not a supported field type");
  const auto geometry = GetGeometry();
  if (geometry == nullptr) {
    throw pcms_error(
      "CreatePointEvaluator: this source does not evaluate fields at points");
  }
  if (bound == nullptr) {
    throw pcms_error("CreatePointEvaluator: BoundPoints must not be null");
  }
  if (&detail::LeafGeometry(*bound) != geometry.get() &&
      std::ranges::none_of(detail::Levels(*bound), [&](const auto& level) {
        return level.geometry == geometry;
      })) {
    throw pcms_error("CreatePointEvaluator: the BoundPoints belongs to "
                     "another geometry; bind this source's geometry to the "
                     "points");
  }
  if (!Supports(op)) {
    throw pcms_error("CreatePointEvaluator: " + std::string(ToString(op)) +
                     " is not supported by this source");
  }
  if (auto routed = detail::CreateDistributedPointEvaluator(
        *this, detail::TypeEnumFromType<T>(), bound, op)) {
    return std::get<std::unique_ptr<PointEvaluator<T>>>(std::move(*routed));
  }
  return std::get<std::unique_ptr<PointEvaluator<T>>>(CreatePointEvaluatorImpl(
    detail::TypeEnumFromType<T>(), std::move(bound), op));
}

} // namespace pcms

#include "pcms/field/detail/point_evaluator_factory.hpp"

#endif // PCMS_FIELD_POINT_EVALUATOR_FACTORY_HPP
