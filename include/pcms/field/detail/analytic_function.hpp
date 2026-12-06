#ifndef PCMS_FIELD_DETAIL_ANALYTIC_FUNCTION_HPP
#define PCMS_FIELD_DETAIL_ANALYTIC_FUNCTION_HPP

#include "pcms/field/field_data.hpp"
#include "pcms/field/field_layout.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/detail/memory_spaces.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <array>
#include <cstdint>
#include <memory>
#include <type_traits>
#include <utility>

namespace pcms::detail
{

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

/// @brief The data of an analytic function: what gives its values.
template <typename T>
class AnalyticDataBase : public FieldData<T>
{
public:
  explicit AnalyticDataBase(ValueBasis basis) : basis_(std::move(basis)) {}

  [[nodiscard]] FieldValueType GetValueType() const override
  {
    return FieldValueType::Scalar;
  }

  [[nodiscard]] const ValueBasis& GetValueBasis() const override
  {
    return basis_;
  }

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
  AnalyticData(F fn, ValueBasis basis)
    : AnalyticDataBase<T>(std::move(basis)), fn_(std::move(fn))
  {
  }

  [[nodiscard]] F& Functor() noexcept { return fn_; }
  [[nodiscard]] const F& Functor() const noexcept { return fn_; }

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

/// @brief A space of analytic functions of value type T: a geometry covering
///        all of `system` and an empty layout of `num_components`, whose
///        functions hold AnalyticDataBase<T>.
template <typename T>
class AnalyticSpaceBase : public FunctionSpace
{
public:
  /// @throws pcms_error if `system` is null or `num_components` is not
  ///         positive
  AnalyticSpaceBase(std::shared_ptr<const CoordinateSystem> system,
                    int num_components)
    : AnalyticSpaceBase(CreateParts(std::move(system), num_components))
  {
  }

protected:
  /// @throws pcms_error: functions of this space are created from their data
  [[nodiscard]] FieldDataVariant CreateFieldData(
    Type storage_type, ValueBasis basis) const override;

  /// @throws pcms_error unless `data` is an AnalyticDataBase<T>
  void ValidateFieldData(const FieldDataVariant& data) const override;

private:
  using Parts = std::pair<std::shared_ptr<const FieldLayout>,
                          std::shared_ptr<const PointEvaluatorFactory>>;

  explicit AnalyticSpaceBase(const Parts& parts)
    : FunctionSpace(parts.first, parts.second, parts.second->GetGeometry())
  {
  }

  [[nodiscard]] static Parts CreateParts(
    std::shared_ptr<const CoordinateSystem> system, int num_components);
};

extern template class AnalyticSpaceBase<std::int32_t>;
extern template class AnalyticSpaceBase<std::int64_t>;
extern template class AnalyticSpaceBase<float>;
extern template class AnalyticSpaceBase<double>;

} // namespace pcms::detail

#endif // PCMS_FIELD_DETAIL_ANALYTIC_FUNCTION_HPP
