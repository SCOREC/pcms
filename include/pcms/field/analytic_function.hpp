#ifndef PCMS_FIELD_ANALYTIC_FUNCTION_HPP
#define PCMS_FIELD_ANALYTIC_FUNCTION_HPP

#include "pcms/field/field.hpp"
#include "pcms/field/field_metadata.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/types.hpp"
#include "pcms/field/detail/analytic_function.hpp"
#include <memory>
#include <string>
#include <utility>

namespace pcms
{

/// The coordinates x(d) of the point an analytic functor evaluates.
using AnalyticPoint =
  Rank1View<const Real, DeviceMemorySpace, Kokkos::layout_stride>;

/// The values v(c) an analytic functor writes, for T = Real.
using AnalyticValue = Rank1View<Real, DeviceMemorySpace, Kokkos::layout_stride>;

/// @brief The space of the evaluation-only functions on all of a coordinate
///        system's space, each given point by point by a functor, in that
///        system's coordinates.
///
/// A functor is run on the device for one point at a time: either
/// `fn(const AnalyticPoint& x, const AnalyticValue& v)`, writing every
/// component v(c) (v a Rank1View<T, DeviceMemorySpace, Kokkos::layout_stride>
/// for another T), or, for a scalar of one component,
/// `fn(const AnalyticPoint& x) -> T`. Functions of one space may have
/// functors of different types. Each function holds its own functor; every
/// evaluation copies it to the device, so changes made through
/// AnalyticFunctor are seen by the next one. The space binds every point
/// without a search (periodic axes reduced into [-length / 2, length / 2)),
/// evaluates DifferentialOperator::Value only and holds no DOFs: transfer its
/// functions with CreateInterpolator or CreateProjection, through
/// CreateMappedSpace for a target in another coordinate system.
class AnalyticSpace final : public FunctionSpace
{
public:
  /// @param basis basis of the values the functors write; an unset system is
  ///        `system`
  /// @param num_components the components of v
  /// @throws pcms_error if `system` is null, `num_components` is not positive
  ///         or `basis` does not fit it
  AnalyticSpace(std::shared_ptr<const CoordinateSystem> system,
                ValueBasis basis, int num_components);

  using FunctionSpace::CreateFunction;

  /// @brief Creates the function given by `fn`, in the space's basis.
  /// @throws pcms_error if fn(x) returns a value and the space is not of
  ///         scalars of one component, or the space is not owned by a
  ///         std::shared_ptr
  template <typename T = Real, typename F>
    requires detail::AnalyticFunctorOf<F, T>
  [[nodiscard]] Function<T> CreateFunction(F fn, std::string name = "") const
  {
    if constexpr (!detail::WritesComponents<T, F>) {
      if (GetLayout()->GetNumComponents() != 1 || basis_.Rank() != 0) {
        throw pcms_error("AnalyticSpace::CreateFunction: fn(x) returns one "
                         "value, so the space must be of scalars of one "
                         "component; write vectors with fn(x, v)");
      }
    }
    return CreateFunction<T>(
      std::unique_ptr<detail::AnalyticDataBase<T>>(
        std::make_unique<detail::AnalyticData<T, F>>(std::move(fn))),
      std::move(name));
  }

  /// @brief Creates the function whose values `data` writes, in the space's
  ///        basis.
  /// @throws pcms_error if `data` is null or the space is not owned by a
  ///         std::shared_ptr
  template <typename T>
  [[nodiscard]] Function<T> CreateFunction(
    std::unique_ptr<detail::AnalyticDataBase<T>> data,
    std::string name = "") const
  {
    if (data == nullptr) {
      throw pcms_error("AnalyticSpace::CreateFunction: data must not be null");
    }
    data->SetValueBasis(basis_);
    return FunctionSpace::CreateFunction<T>(
      FieldMetadata{.name = std::move(name)},
      std::unique_ptr<FieldData<T>>(std::move(data)));
  }

protected:
  /// @throws pcms_error: analytic functions are created from a functor
  [[nodiscard]] FieldDataVariant CreateFieldData(
    Type storage_type, ValueBasis basis) const override;

  /// @throws pcms_error unless `data` is the data of an analytic function
  void ValidateFieldData(const FieldDataVariant& data) const override;

private:
  PointEvaluatorVariant CreatePointEvaluatorImpl(
    Type value_type, std::shared_ptr<const BoundPoints> bound,
    DifferentialOperator op) const override;

  ValueBasis basis_;
};

/// @brief The space of analytic functions on all of `system`'s space.
/// @param basis basis of the values the functors write; an unset system is
///        `system`
/// @param num_components the components of v
/// @throws pcms_error as AnalyticSpace
[[nodiscard]] std::shared_ptr<const AnalyticSpace> CreateAnalyticSpace(
  std::shared_ptr<const CoordinateSystem> system, ValueBasis basis = {},
  int num_components = 1);

/// @return the functor of `f`, which its next evaluation uses
/// @throws pcms_error if `f` is not a function of a functor of type F
template <typename F, typename T>
[[nodiscard]] F& AnalyticFunctor(Function<T>& f)
{
  auto* data = dynamic_cast<detail::AnalyticData<T, F>*>(&f.GetData());
  if (data == nullptr) {
    throw pcms_error("AnalyticFunctor: not a function of this functor type");
  }
  return data->Functor();
}

/// @return the functor of `f`
/// @throws pcms_error if `f` is not a function of a functor of type F
template <typename F, typename T>
[[nodiscard]] const F& AnalyticFunctor(const Function<T>& f)
{
  const auto* data =
    dynamic_cast<const detail::AnalyticData<T, F>*>(&f.GetData());
  if (data == nullptr) {
    throw pcms_error("AnalyticFunctor: not a function of this functor type");
  }
  return data->Functor();
}

/// @brief The function given by `fn`, of a space of its own:
///        CreateAnalyticSpace(system, basis, num_components)
///        ->CreateFunction<T>(fn, "analytic").
/// @throws pcms_error as AnalyticSpace and AnalyticSpace::CreateFunction
template <typename T = Real, typename F>
[[nodiscard]] Function<T> CreateAnalyticFunction(
  const F& fn, std::shared_ptr<const CoordinateSystem> system,
  ValueBasis basis = {}, int num_components = 1)
{
  return CreateAnalyticSpace(std::move(system), std::move(basis),
                             num_components)
    ->CreateFunction<T>(fn, "analytic");
}

} // namespace pcms

#endif // PCMS_FIELD_ANALYTIC_FUNCTION_HPP
