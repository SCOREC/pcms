#ifndef PCMS_FIELD_DETAIL_ANALYTIC_FUNCTION_HPP
#define PCMS_FIELD_DETAIL_ANALYTIC_FUNCTION_HPP

#include "pcms/field/field_data.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/detail/memory_spaces.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <type_traits>
#include <utility>

namespace pcms::detail
{

/// @brief Whether fn(x, v) writes every component (else v(0) = fn(x)).
template <typename T, typename F>
inline constexpr bool WritesComponents = std::is_invocable_v<
  const F&,
  const Rank1View<const Real, DeviceMemorySpace, Kokkos::layout_stride>&,
  const Rank1View<T, DeviceMemorySpace, Kokkos::layout_stride>&>;

/// @brief Whether fn(x) returns the value of a scalar.
template <typename T, typename F>
inline constexpr bool ReturnsValue = std::is_invocable_r_v<
  T, const F&,
  const Rank1View<const Real, DeviceMemorySpace, Kokkos::layout_stride>&>;

/// @brief Whether F, copied to the device, gives values of type T as
///        fn(x, v) or fn(x) -> T.
template <typename F, typename T>
concept AnalyticFunctorOf = std::is_copy_constructible_v<F> &&
                            (WritesComponents<T, F> || ReturnsValue<T, F>);

/// @brief The data of an analytic function, in the basis of its space.
template <typename T>
class AnalyticDataBase : public FieldData<T>
{
public:
  [[nodiscard]] FieldValueType GetValueType() const override
  {
    return FieldValueType::Scalar;
  }

  [[nodiscard]] const ValueBasis& GetValueBasis() const override
  {
    return basis_;
  }

  /// @brief Sets the basis of the values, the basis of the space.
  void SetValueBasis(ValueBasis basis) { basis_ = std::move(basis); }

  /// @brief Writes v(i, c) for each point i of `found`, at x(i, d).
  virtual void Evaluate(Rank2View<const Real, DeviceMemorySpace> x,
                        Rank1View<const LO, DeviceMemorySpace> found,
                        Rank2View<T, DeviceMemorySpace> v) const = 0;

private:
  ValueBasis basis_;
};

/// @brief The data of an analytic function given by a functor fn(x, v) or
///        fn(x) of one point, run on the device.
template <typename T, typename F>
class AnalyticData final : public AnalyticDataBase<T>
{
public:
  explicit AnalyticData(F fn) : fn_(std::move(fn)) {}

  [[nodiscard]] F& Functor() noexcept { return fn_; }
  [[nodiscard]] const F& Functor() const noexcept { return fn_; }

  void Evaluate(Rank2View<const Real, DeviceMemorySpace> x,
                Rank1View<const LO, DeviceMemorySpace> found,
                Rank2View<T, DeviceMemorySpace> v) const override
  {
    using Point =
      Rank1View<const Real, DeviceMemorySpace, Kokkos::layout_stride>;
    using Value = Rank1View<T, DeviceMemorySpace, Kokkos::layout_stride>;
    const F fn = fn_;
    const auto n = static_cast<LO>(found.extent(0));
    if constexpr (WritesComponents<T, F>) {
      ForEach(
        "pcms::AnalyticFunction", n, KOKKOS_LAMBDA(const LO k) {
          const auto xk = Kokkos::submdspan(x, found(k), Kokkos::full_extent);
          const auto vk = Kokkos::submdspan(v, found(k), Kokkos::full_extent);
          fn(Point(xk.data_handle(), xk.mapping()),
             Value(vk.data_handle(), vk.mapping()));
        });
    } else {
      ForEach(
        "pcms::AnalyticFunction", n, KOKKOS_LAMBDA(const LO k) {
          const auto xk = Kokkos::submdspan(x, found(k), Kokkos::full_extent);
          v(found(k), 0) = fn(Point(xk.data_handle(), xk.mapping()));
        });
    }
  }

private:
  F fn_;
};

} // namespace pcms::detail

#endif // PCMS_FIELD_DETAIL_ANALYTIC_FUNCTION_HPP
