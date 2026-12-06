#ifndef PCMS_FIELD_ANALYTIC_FUNCTION_HPP
#define PCMS_FIELD_ANALYTIC_FUNCTION_HPP

#include "pcms/field/field.hpp"
#include "pcms/field/field_metadata.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/types.hpp"
#include "pcms/utility/detail/types.hpp"
#include "pcms/field/detail/analytic_function.hpp"
#include "pcms/field/detail/value_view.hpp"
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

namespace pcms
{

/// The coordinates x(d) of the point an analytic functor evaluates.
using AnalyticPoint =
  Rank1View<const Real, DeviceMemorySpace, Kokkos::layout_stride>;

/// The values v(c) an analytic functor writes, for T = Real.
using AnalyticValue = Rank1View<Real, DeviceMemorySpace, Kokkos::layout_stride>;

/// @brief The space of the evaluation-only functions on all of a coordinate
///        system's space given point by point by a functor of type F, in
///        that system's coordinates.
///
/// F is run on the device for one point at a time: either
/// `fn(const AnalyticPoint& x, const AnalyticValue& v)`, writing every
/// component v(c) (v a Rank1View<T, DeviceMemorySpace, Kokkos::layout_stride>
/// for another T), or, for a scalar of one component,
/// `fn(const AnalyticPoint& x) -> T`. Each function holds its own F; every
/// evaluation copies it to the device, so changes made through
/// AnalyticFunctor are seen by the next one. The space binds every point
/// without a search (periodic axes reduced into [-length / 2, length / 2)),
/// evaluates DifferentialOperator::Value only and holds no DOFs: transfer its
/// functions with CreateInterpolator or CreateProjection, through
/// CreateMappedSpace for a target in another coordinate system.
template <typename F, typename T = Real>
class AnalyticSpace final : public detail::AnalyticSpaceBase<T>
{
  static_assert(detail::WritesComponents<T, F> || detail::ReturnsValue<T, F>,
                "AnalyticSpace: F must be callable as "
                "fn(const AnalyticPoint&, const AnalyticValue&) or "
                "fn(const AnalyticPoint&) -> T");
  static_assert(std::is_copy_constructible_v<F>,
                "AnalyticSpace: F must be copyable to the device");

public:
  /// @param basis basis of the values F writes; an unset system is `system`
  /// @param num_components the components of v
  /// @throws pcms_error if `system` is null, `basis` does not fit
  ///         `num_components`, or F returns a value and the space is not of
  ///         scalars of one component
  AnalyticSpace(std::shared_ptr<const CoordinateSystem> system,
                ValueBasis basis, int num_components)
    : detail::AnalyticSpaceBase<T>(std::move(system), num_components),
      basis_(detail::CreationBasis(this->GetCoordinateSystem(), num_components,
                                   std::move(basis)))
  {
    CheckReturnedValue(basis_, num_components);
  }

  using FunctionSpace::CreateFunction;

  /// @brief Creates the function given by `fn`, in the space's basis.
  /// @throws pcms_error if the space is not owned by a std::shared_ptr
  [[nodiscard]] Function<T> CreateFunction(F fn, std::string name = "") const
  {
    return FunctionSpace::CreateFunction<T>(
      FieldMetadata{.name = std::move(name)},
      std::make_unique<detail::AnalyticData<T, F>>(std::move(fn), basis_));
  }

protected:
  /// @brief The data of a function given by a default-constructed F.
  /// @throws pcms_error if F is not default-constructible, `storage_type` is
  ///         not T, or F returns a value and `basis` is not of a scalar
  [[nodiscard]] FieldDataVariant CreateFieldData(
    Type storage_type, ValueBasis basis) const override
  {
    if (storage_type != detail::TypeEnumFromType<T>()) {
      throw pcms_error("AnalyticSpace::CreateFunction: the space's functions "
                       "have another value type");
    }
    if constexpr (std::is_default_constructible_v<F>) {
      CheckReturnedValue(basis, this->GetLayout()->GetNumComponents());
      return std::unique_ptr<FieldData<T>>(
        std::make_unique<detail::AnalyticData<T, F>>(F{}, std::move(basis)));
    } else {
      throw pcms_error("AnalyticSpace::CreateFunction: the functor type is "
                       "not default-constructible; create the function with "
                       "CreateFunction(F fn)");
    }
  }

  /// @throws pcms_error unless `data` is the data of a function of an
  ///         AnalyticSpace of F
  void ValidateFieldData(const FieldDataVariant& data) const override
  {
    const auto* typed = std::get_if<std::unique_ptr<FieldData<T>>>(&data);
    if (typed == nullptr || dynamic_cast<const detail::AnalyticData<T, F>*>(
                              typed->get()) == nullptr) {
      throw pcms_error("AnalyticSpace::CreateFunction: the data is not of a "
                       "function of this functor type");
    }
  }

private:
  static void CheckReturnedValue([[maybe_unused]] const ValueBasis& basis,
                                 [[maybe_unused]] int num_components)
  {
    if constexpr (!detail::WritesComponents<T, F>) {
      if (num_components != 1 || basis.Rank() != 0) {
        throw pcms_error("AnalyticSpace: fn(x) returns one value, so each "
                         "function must be a scalar of one component; write "
                         "vectors with fn(x, v)");
      }
    }
  }

  ValueBasis basis_;
};

/// @brief The space of the analytic functions given by functors of type F.
/// @param basis basis of the values F writes; an unset system is `system`
/// @param num_components the components of v
/// @throws pcms_error as AnalyticSpace
template <typename F, typename T = Real>
[[nodiscard]] std::shared_ptr<const AnalyticSpace<F, T>> CreateAnalyticSpace(
  std::shared_ptr<const CoordinateSystem> system, ValueBasis basis = {},
  int num_components = 1)
{
  return std::make_shared<const AnalyticSpace<F, T>>(
    std::move(system), std::move(basis), num_components);
}

/// @return the functor of `f`, which its next evaluation uses
/// @throws pcms_error if `f` is not a function of an AnalyticSpace of F
template <typename F, typename T>
[[nodiscard]] F& AnalyticFunctor(Function<T>& f)
{
  auto* data = dynamic_cast<detail::AnalyticData<T, F>*>(&f.GetData());
  if (data == nullptr) {
    throw pcms_error("AnalyticFunctor: the function is not of an analytic "
                     "space of this functor type");
  }
  return data->Functor();
}

/// @return the functor of `f`
/// @throws pcms_error if `f` is not a function of an AnalyticSpace of F
template <typename F, typename T>
[[nodiscard]] const F& AnalyticFunctor(const Function<T>& f)
{
  const auto* data =
    dynamic_cast<const detail::AnalyticData<T, F>*>(&f.GetData());
  if (data == nullptr) {
    throw pcms_error("AnalyticFunctor: the function is not of an analytic "
                     "space of this functor type");
  }
  return data->Functor();
}

/// @brief The function given by `fn`, of a space of its own:
///        CreateAnalyticSpace<F, T>(system, basis, num_components)
///        ->CreateFunction(fn, "analytic").
/// @throws pcms_error as AnalyticSpace
template <typename T = Real, typename F>
[[nodiscard]] Function<T> CreateAnalyticFunction(
  const F& fn, std::shared_ptr<const CoordinateSystem> system,
  ValueBasis basis = {}, int num_components = 1)
{
  return CreateAnalyticSpace<F, T>(std::move(system), std::move(basis),
                                   num_components)
    ->CreateFunction(fn, "analytic");
}

} // namespace pcms

#endif // PCMS_FIELD_ANALYTIC_FUNCTION_HPP
