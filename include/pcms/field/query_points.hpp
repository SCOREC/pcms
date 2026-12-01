#ifndef PCMS_FIELD_QUERY_POINTS_HPP
#define PCMS_FIELD_QUERY_POINTS_HPP

#include "pcms/utility/coordinate_view.hpp"
#include "pcms/field/differential_operator.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/out_of_bounds_policy.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/field/value_array.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/geometry/bound_points.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <variant>

namespace pcms
{

/// @brief Evaluation at points that move between calls: one BoundPoints on a
///        geometry, rebound in place by Locate, and the evaluators of the
///        functions evaluated on it, created on first use after each Locate.
///
/// Locate releases the evaluators before it rebinds, so Geometry::Rebind
/// reuses the BoundPoints's storage unless the caller still holds it
/// through Bound(). Evaluators of an Interpolator hold their own bound
/// source and are not affected. Not thread-safe.
///
/// Points in another coordinate system are located on the geometry of the
/// space seen through a map from that system:
/// @code
/// QueryPoints q(CreateMappedSpace(space, map)->GetGeometry(), policy);
/// q.Locate(points);
/// auto values = q.Evaluate(f);
/// @endcode
class QueryPoints
{
public:
  /// @param geometry geometry the points are located on
  /// @param policy out-of-bounds policy of the evaluation
  /// @throws pcms_error if `geometry` is null
  explicit QueryPoints(std::shared_ptr<const Geometry> geometry,
                       OutOfBoundsPolicy policy = {});

  /// @brief Binds the points on the first call and rebinds them after,
  ///        reusing the storage when they do not outgrow it; drops the
  ///        evaluators.
  /// @param coords query points, as for Geometry::Bind; may be released after
  /// @throws pcms_error as Geometry::Bind; no points are located after a throw
  void Locate(CoordinateView<DeviceMemorySpace> coords);

  /// @brief `op` of `function` at the located points.
  ///
  /// The evaluator for (function's space, op) is created on first use after
  /// Locate and reused.
  /// @param out output, shaped and tagged as PointEvaluator::Evaluate requires
  /// @throws pcms_error if Locate was not called (or threw), the space is
  ///         neither on this geometry nor on the geometry of an inner bind of
  ///         its binds, or the space does not support `op`; otherwise
  ///         as PointEvaluator::Evaluate
  template <typename T>
  void Evaluate(const Function<T>& function,
                ValueView<T, DeviceMemorySpace> out,
                DifferentialOperator op = DifferentialOperator::Value)
  {
    Evaluator("QueryPoints::Evaluate", function, op).Evaluate(function, out);
  }

  /// @return `op` of `function` at the located points, in the basis
  ///         Evaluate writes
  /// @throws pcms_error as Evaluate
  template <typename T>
  [[nodiscard]] ValueArray<T, DeviceMemorySpace> Evaluate(
    const Function<T>& function,
    DifferentialOperator op = DifferentialOperator::Value)
  {
    return Evaluator("QueryPoints::Evaluate", function, op).Evaluate(function);
  }

  /// @return zeros shaped and tagged as Evaluate's output for `op` of
  ///         `function` at the located points; a Locate that changes the
  ///         number of points needs a new output
  /// @throws pcms_error as Evaluate
  template <typename T>
  [[nodiscard]] ValueArray<T, DeviceMemorySpace> CreateOutput(
    const Function<T>& function,
    DifferentialOperator op = DifferentialOperator::Value)
  {
    return Evaluator("QueryPoints::CreateOutput", function, op)
      .CreateOutput(function);
  }

  /// @return the BoundPoints of the located points (FoundPoints(),
  ///         MissingPoints()), or null before Locate. A copy held past the
  ///         next Locate keeps these points; that Locate then binds anew
  ///         instead of reusing the storage.
  [[nodiscard]] const std::shared_ptr<const BoundPoints>& Bound() const noexcept
  {
    return bound_;
  }

private:
  // the evaluator of (function's space, op) at the located points
  template <typename T>
  const PointEvaluator<T>& Evaluator(const char* caller,
                                     const Function<T>& function,
                                     DifferentialOperator op)
  {
    if (bound_ == nullptr) {
      throw pcms_error(std::string(caller) +
                       ": no points are located; call Locate first");
    }
    Key key{function.GetSpacePtr(), op, detail::TypeEnumFromType<T>()};
    auto it = evaluators_.find(key);
    if (it == evaluators_.end()) {
      auto evaluator =
        function.GetSpace().template CreatePointEvaluator<T>(bound_, op);
      it = evaluators_.emplace(std::move(key), std::move(evaluator)).first;
    }
    return *std::get<std::unique_ptr<PointEvaluator<T>>>(it->second);
  }

  // the space is held so that its address is not reused by another space
  using Key = std::tuple<std::shared_ptr<const FunctionSpace>,
                         DifferentialOperator, Type>;

  std::shared_ptr<const Geometry> geometry_;
  OutOfBoundsPolicy policy_;
  std::shared_ptr<const BoundPoints> bound_;
  std::map<Key, PointEvaluatorVariant> evaluators_;
};

/// @brief `op` of `function` at `points`, in one call.
///
/// Binds `points` on every call: for repeated evaluation at moving points use
/// QueryPoints, and for fixed points bind once and keep the evaluators.
/// @param points query points, as for Geometry::Bind
/// @param out output, shaped and tagged as PointEvaluator::Evaluate requires
/// @param policy out-of-bounds policy
/// @throws pcms_error if the function's space does not evaluate at points, or
///         as QueryPoints::Locate and QueryPoints::Evaluate
template <typename T>
void Evaluate(const Function<T>& function,
              CoordinateView<DeviceMemorySpace> points,
              ValueView<T, DeviceMemorySpace> out,
              DifferentialOperator op = DifferentialOperator::Value,
              OutOfBoundsPolicy policy = {})
{
  QueryPoints query(function.GetSpace().GetGeometry(), policy);
  query.Locate(std::move(points));
  query.Evaluate(function, std::move(out), op);
}

/// @brief `op` of `function` at `points`, in one call, as Evaluate into an
///        output.
/// @return the values, in the basis QueryPoints::Evaluate writes
template <typename T>
[[nodiscard]] ValueArray<T, DeviceMemorySpace> Evaluate(
  const Function<T>& function, CoordinateView<DeviceMemorySpace> points,
  DifferentialOperator op = DifferentialOperator::Value,
  OutOfBoundsPolicy policy = {})
{
  QueryPoints query(function.GetSpace().GetGeometry(), policy);
  query.Locate(std::move(points));
  return query.Evaluate(function, op);
}

} // namespace pcms

#endif // PCMS_FIELD_QUERY_POINTS_HPP
