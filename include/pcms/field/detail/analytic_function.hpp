#ifndef PCMS_FIELD_DETAIL_ANALYTIC_FUNCTION_HPP
#define PCMS_FIELD_DETAIL_ANALYTIC_FUNCTION_HPP

#include "pcms/field/function_space.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/detail/memory_spaces.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <array>
#include <memory>
#include <type_traits>

namespace pcms::detail
{

/// @brief A function of the points of a bind.
template <typename T>
class PointFunction
{
public:
  /// @brief Writes v(i, c) for each point i of `found`, at x(i, d).
  virtual void Evaluate(Rank2View<const Real, DeviceMemorySpace> x,
                        Rank1View<const LO, DeviceMemorySpace> found,
                        Rank2View<T, DeviceMemorySpace> v) const = 0;

  virtual ~PointFunction() noexcept = default;
};

/// @return row `i` of `view`
template <typename T>
KOKKOS_INLINE_FUNCTION Rank1View<T, DeviceMemorySpace, Kokkos::layout_stride>
Row(const Rank2View<T, DeviceMemorySpace>& view, LO i)
{
  using Extents = Kokkos::dextents<LO, 1>;
  return Rank1View<T, DeviceMemorySpace, Kokkos::layout_stride>(
    view.data_handle() + view.mapping()(i, 0),
    Kokkos::layout_stride::mapping<Extents>(
      Extents(view.extent(1)),
      std::array<LO, 1>{static_cast<LO>(view.stride(1))}));
}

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

/// @brief The PointFunction of a callable fn(x, v) or fn(x) of one point,
///        run on the device.
template <typename T, typename F>
class PointFunctionOf final : public PointFunction<T>
{
public:
  explicit PointFunctionOf(const F& fn) : fn_(fn) {}

  void Evaluate(Rank2View<const Real, DeviceMemorySpace> x,
                Rank1View<const LO, DeviceMemorySpace> found,
                Rank2View<T, DeviceMemorySpace> v) const override
  {
    const F fn = fn_;
    const auto n = static_cast<LO>(found.extent(0));
    if constexpr (WritesComponents<T, F>) {
      ForEach(
        "pcms::AnalyticFunction", n,
        KOKKOS_LAMBDA(const LO k) { fn(Row(x, found(k)), Row(v, found(k))); });
    } else {
      ForEach(
        "pcms::AnalyticFunction", n,
        KOKKOS_LAMBDA(const LO k) { v(found(k), 0) = fn(Row(x, found(k))); });
    }
  }

private:
  F fn_;
};

/// @brief The space of an analytic function: `fn` on a geometry covering all
///        of `system`, with an empty layout of `num_components`.
/// @throws pcms_error if `fn` or `system` is null
template <typename T>
[[nodiscard]] std::shared_ptr<const FunctionSpace> CreateAnalyticSpace(
  std::shared_ptr<const PointFunction<T>> fn,
  std::shared_ptr<const CoordinateSystem> system, int num_components);

} // namespace pcms::detail

#endif // PCMS_FIELD_DETAIL_ANALYTIC_FUNCTION_HPP
