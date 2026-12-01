#include "pcms/transfer/interpolator.hpp"

namespace pcms
{

namespace detail
{

std::shared_ptr<const FunctionSpace> RequireNodalTarget(
  std::shared_ptr<const FunctionSpace> target_space)
{
  if (!target_space->HasNodalDOFs()) {
    throw pcms_error("Interpolator: the target's DOFs are not values at "
                     "points (coefficients, modes or weights); use "
                     "CreateProjection");
  }
  return target_space;
}

} // namespace detail

} // namespace pcms
