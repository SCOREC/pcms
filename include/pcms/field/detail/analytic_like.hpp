#ifndef PCMS_FIELD_DETAIL_ANALYTIC_LIKE_HPP
#define PCMS_FIELD_DETAIL_ANALYTIC_LIKE_HPP

#include "pcms/field/analytic_function.hpp"
#include "pcms/field/field.hpp"

namespace pcms::detail
{

/// @brief The analytic function `fn` in the coordinate system, value basis and
///        components of `like`.
template <typename T, typename F>
[[nodiscard]] Function<T> AnalyticLike(const F& fn, const Function<T>& like)
{
  return CreateAnalyticFunction<T>(fn, like.GetSpace().GetCoordinateSystem(),
                                   like.GetData().GetValueBasis(),
                                   like.GetLayout().GetNumComponents());
}

} // namespace pcms::detail

#endif // PCMS_FIELD_DETAIL_ANALYTIC_LIKE_HPP
