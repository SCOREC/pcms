#ifndef PCMS_UTILITY_DETAIL_COORDINATE_SYSTEM_HPP
#define PCMS_UTILITY_DETAIL_COORDINATE_SYSTEM_HPP

#include "pcms/utility/coordinate_system.hpp"
#include <memory>
#include <string>

namespace pcms::detail
{

[[nodiscard]] inline bool SameCoordinateSystem(
  const std::shared_ptr<const CoordinateSystem>& a,
  const std::shared_ptr<const CoordinateSystem>& b) noexcept
{
  if (a == nullptr || b == nullptr) {
    return a == b;
  }
  return *a == *b;
}

/// @return whether points of `query` are points of `system`: the same system,
///         or one of the same kind whose periods are integer multiples of
///         those of `system` (`system` is a wedge of it)
[[nodiscard]] bool SameChart(const CoordinateSystem& query,
                             const CoordinateSystem& system) noexcept;

/// @return the kind of `system` and its periodic axes
[[nodiscard]] std::string Label(const CoordinateSystem& system);

/// A Cartesian system whose dimension is not yet known ("cartesian
/// (dimension deferred)"): ResolveCoordinateSystem replaces it by the
/// Cartesian system of the data's dimension.
[[nodiscard]] std::shared_ptr<const CoordinateSystem> DeferredCartesian();

/// @return whether `system` is Cartesian, of any dimension (deferred
///         included)
[[nodiscard]] bool IsCartesian(const CoordinateSystem& system) noexcept;

/// @brief The Christoffel symbols of the second kind of `system` at points.
/// @param points [points][dimension] coordinates in `system`
/// @return Gamma(p, k, i, j) = Gamma^k_ij, or an empty view if they are zero
///         everywhere
/// @throws pcms_error unless `system` is Cartesian or cylindrical
[[nodiscard]] Kokkos::View<const Real****, DeviceMemorySpace> Christoffel(
  const CoordinateSystem& system,
  Rank2View<const Real, DeviceMemorySpace> points);

[[nodiscard]] std::shared_ptr<const CoordinateSystem> ResolveCoordinateSystem(
  std::shared_ptr<const CoordinateSystem> system, int dim);

} // namespace pcms::detail

#endif // PCMS_UTILITY_DETAIL_COORDINATE_SYSTEM_HPP
