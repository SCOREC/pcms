#ifndef PCMS_BOUT_DETAIL_REFINE_HPP
#define PCMS_BOUT_DETAIL_REFINE_HPP

#include <pcms/field/function_space.hpp>
#include <memory>

namespace pcms::bout::detail
{

/// @brief P1 on a uniform grid `factor` times finer than the parameter grid
///        of `space`, embedded by the position, metric and volume of `space`
///        interpolated onto it
/// @param space a P1 space on an embedded uniform grid, as MakeSpace builds
/// @throws pcms_error if the geometry of `space` is not embedded
[[nodiscard]] std::shared_ptr<const FunctionSpace> Refine(
  const std::shared_ptr<const FunctionSpace>& space, int factor);

} // namespace pcms::bout::detail

#endif // PCMS_BOUT_DETAIL_REFINE_HPP
