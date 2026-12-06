#ifndef PCMS_FIELD_VALUE_ARRAY_HPP
#define PCMS_FIELD_VALUE_ARRAY_HPP

#include "pcms/field/value_view.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include <Kokkos_Core.hpp>
#include <cstddef>
#include <type_traits>
#include <utility>

namespace pcms
{

/// @brief A ValueView that owns its values. Copies share the values, like
///        copies of a Kokkos::View; the basis is fixed.
template <typename T, typename MemorySpace,
          typename LayoutPolicy =
            detail::default_layout_for_memory_space_t<MemorySpace>>
class ValueArray : public ValueView<T, MemorySpace, LayoutPolicy>
{
  static_assert(!std::is_const_v<T> &&
                  detail::has_kokkos_layout_v<LayoutPolicy>,
                "ValueArray holds mutable values in layout_left or "
                "layout_right");

public:
  /// @brief [num_rows][num_columns] zeros in `basis`
  /// @throws pcms_error as the ValueView of `basis` and `num_columns`
  ValueArray(ValueBasis basis, std::size_t num_rows, std::size_t num_columns)
    : ValueArray(std::move(basis), Storage("values", num_rows, num_columns))
  {
  }

private:
  using Storage =
    Kokkos::View<T**, detail::kokkos_layout_t<LayoutPolicy>, MemorySpace>;

  ValueArray(ValueBasis basis, Storage storage)
    : ValueView<T, MemorySpace, LayoutPolicy>(
        std::move(basis),
        Rank2View<T, MemorySpace, LayoutPolicy>(
          storage.data(), storage.extent(0), storage.extent(1))),
      storage_(std::move(storage))
  {
  }

  Storage storage_;
};

/// @return a host copy of `values`, in the same basis
template <typename T, typename MemorySpace, typename LayoutPolicy>
[[nodiscard]] ValueArray<std::remove_const_t<T>, HostMemorySpace> CopyToHost(
  const ValueView<T, MemorySpace, LayoutPolicy>& values)
{
  static_assert(detail::has_kokkos_layout_v<LayoutPolicy>,
                "CopyToHost copies layout_left or layout_right values");
  using Value = std::remove_const_t<T>;
  using HostLayout = detail::default_layout_for_memory_space_t<HostMemorySpace>;
  using Unmanaged = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
  ValueArray<Value, HostMemorySpace> host(values.GetBasis(), values.extent(0),
                                          values.extent(1));
  if (values.size() == 0) {
    return host;
  }
  const auto from = values.GetValues();
  const auto to = host.GetValues();
  Kokkos::View<const Value**, detail::kokkos_layout_t<LayoutPolicy>,
               MemorySpace, Unmanaged>
    src(from.data_handle(), from.extent(0), from.extent(1));
  Kokkos::View<Value**, detail::kokkos_layout_t<HostLayout>, HostMemorySpace,
               Unmanaged>
    dest(to.data_handle(), to.extent(0), to.extent(1));
  DeepCopyMismatchLayouts(dest, src);
  return host;
}

} // namespace pcms

#endif // PCMS_FIELD_VALUE_ARRAY_HPP
