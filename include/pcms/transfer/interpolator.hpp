#ifndef PCMS_TRANSFER_INTERPOLATOR_HPP
#define PCMS_TRANSFER_INTERPOLATOR_HPP

#include "pcms/field/detail/analytic_like.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/out_of_bounds_policy.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/transfer/detail/interpolator.hpp"
#include "pcms/transfer/transfer_operator.hpp"
#include "pcms/utility/types.hpp"
#include <memory>

namespace pcms
{

/// Point interpolation of `source` at the DOF holders of `target_space`. The
/// target's DOF-holder coordinates are localized once, here; Apply only
/// evaluates, so call it repeatedly in a coupling loop. The operator holds
/// `source` and `target_space`.
///
///   auto interp = CreateInterpolator(src_space, tgt_space);
///   interp->Apply(src_field, tgt_field);
///
/// @param source evaluated at the target's DOF-holder coordinates: a space or
///        a derivative source (CovariantDerivative, Divergence, Curl); a source
///        in another coordinate system is wrapped with CreateMappedSpace
/// @param target_space space whose DOF holders receive the values; its basis
///        must be the basis the source's evaluators write
/// @param policy out-of-bounds policy for the evaluation
/// @throws pcms_error if `source` or `target_space` is null, the source has no
///         geometry, or the target's DOFs are not values at its DOF holders
template <typename T = Real>
[[nodiscard]] std::unique_ptr<TransferOperator<T>> CreateInterpolator(
  std::shared_ptr<const PointEvaluatorFactory> source,
  std::shared_ptr<const FunctionSpace> target_space,
  OutOfBoundsPolicy policy = {})
{
  return std::make_unique<detail::Interpolator<T>>(
    std::move(source), std::move(target_space), policy);
}

/// @brief Interpolates `source` at the DOF holders of `target`'s space, as
///        CreateInterpolator(source's space, target's space)->Apply does. A
///        convenience for a one-off transfer: build the operator once with
///        CreateInterpolator for repeated use.
/// @throws pcms_error as CreateInterpolator and TransferOperator::Apply
template <typename T>
void Interpolate(const Function<T>& source, Function<T>& target)
{
  CreateInterpolator<T>(source.GetSpacePtr(), target.GetSpacePtr())
    ->Apply(source, target);
}

/// @brief Interpolates the analytic function `fn` at the DOF holders of
///        `target`'s space. fn takes points in `target`'s coordinate system
///        and writes values in its value basis.
/// @throws pcms_error as AnalyticSpace::CreateFunction and Interpolate
template <typename T, typename F>
  requires detail::AnalyticFunctorOf<F, T>
void Interpolate(const F& fn, Function<T>& target)
{
  Interpolate(detail::AnalyticLike(fn, target), target);
}

} // namespace pcms

#endif // PCMS_TRANSFER_INTERPOLATOR_HPP
