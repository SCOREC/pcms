#ifndef PCMS_FIELD_FIELD_OPS_HPP
#define PCMS_FIELD_FIELD_OPS_HPP

#include "pcms/field/detail/field_data.hpp"
#include "pcms/field/field.hpp"

#include <array>
#include <span>
#include <utility>

namespace pcms
{

/// @return the smallest coefficient of `x` over the coefficients every rank
///         owns, all components together. Collective over the ranks `x` is
///         partitioned over.
/// @throws pcms_error if the kind of `x` provides no coefficient operations
template <typename T>
[[nodiscard]] T Min(const Field<T>& x)
{
  T negated = -detail::MinLocal(x.GetData());
  detail::MaxOverRanks(x.GetData(), std::span<T>(&negated, 1));
  return -negated;
}

/// @return the largest coefficient of `x`, as Min
/// @throws pcms_error as Min
template <typename T>
[[nodiscard]] T Max(const Field<T>& x)
{
  T max = detail::MaxLocal(x.GetData());
  detail::MaxOverRanks(x.GetData(), std::span<T>(&max, 1));
  return max;
}

/// @return Min(x) and Max(x), with one reduction over the ranks
/// @throws pcms_error as Min
template <typename T>
[[nodiscard]] std::pair<T, T> MinMax(const Field<T>& x)
{
  std::array<T, 2> values{-detail::MinLocal(x.GetData()),
                          detail::MaxLocal(x.GetData())};
  detail::MaxOverRanks(x.GetData(), std::span<T>(values));
  return {-values[0], values[1]};
}

} // namespace pcms

#endif // PCMS_FIELD_FIELD_OPS_HPP
