#ifndef PCMS_FIELD_ANALYTIC_FUNCTION_HPP
#define PCMS_FIELD_ANALYTIC_FUNCTION_HPP

#include "pcms/field/field.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/types.hpp"
#include "pcms/field/detail/analytic_function.hpp"
#include <memory>
#include <utility>

namespace pcms
{

/// The coordinates x(d) of the point a CreateAnalyticFunction callable
/// evaluates.
using AnalyticPoint =
  Rank1View<const Real, DeviceMemorySpace, Kokkos::layout_stride>;

/// The values v(c) a CreateAnalyticFunction callable writes, for T = Real.
using AnalyticValue = Rank1View<Real, DeviceMemorySpace, Kokkos::layout_stride>;

/// @brief An evaluation-only function on all of `system`'s space, given point
///        by point by `fn` in `system`'s coordinates.
///
/// `fn` is a KOKKOS_LAMBDA run on the device for one point at a time: either
/// `fn(const AnalyticPoint& x, const AnalyticValue& v)`, writing every
/// component v(c) (v a Rank1View<T, DeviceMemorySpace, Kokkos::layout_stride>
/// for another T), or, for a scalar of one component,
/// `fn(const AnalyticPoint& x) -> T`. The function's space binds every point
/// without a search (periodic axes reduced into [-length / 2, length / 2)),
/// evaluates DifferentialOperator::Value only and holds no DOFs: transfer it
/// with CreateInterpolator or CreateProjection, through CreateMappedSpace for
/// a target in another coordinate system.
/// @param basis basis of the values `fn` writes; an unset system is `system`
/// @param num_components the components of v
/// @throws pcms_error if `system` is null, `basis` does not fit
///         `num_components`, or `fn` returns a value and the function is not
///         a scalar of one component
template <typename T = Real, typename F>
[[nodiscard]] Function<T> CreateAnalyticFunction(
  const F& fn, std::shared_ptr<const CoordinateSystem> system,
  ValueBasis basis = {}, int num_components = 1)
{
  static_assert(detail::WritesComponents<T, F> || detail::ReturnsValue<T, F>,
                "CreateAnalyticFunction: fn must be callable as "
                "fn(const AnalyticPoint&, const AnalyticValue&) or "
                "fn(const AnalyticPoint&) -> T");
  if constexpr (!detail::WritesComponents<T, F>) {
    if (num_components != 1 || basis.Rank() != 0) {
      throw pcms_error("CreateAnalyticFunction: fn(x) returns one value, so "
                       "the function must be a scalar of one component; "
                       "write vectors with fn(x, v)");
    }
  }
  return detail::CreateAnalyticSpace<T>(
           std::make_shared<const detail::PointFunctionOf<T, F>>(fn),
           std::move(system), num_components)
    ->template CreateFunction<T>("analytic", std::move(basis));
}

} // namespace pcms

#endif // PCMS_FIELD_ANALYTIC_FUNCTION_HPP
