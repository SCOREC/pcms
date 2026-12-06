// Part of pcms/field/coordinate_map.hpp, which includes it after declaring
// BoundCoordinateMap and before defining it.
#include "pcms/field/coordinate_map.hpp"
#ifndef PCMS_FIELD_DETAIL_BOUND_COORDINATE_MAP_HPP
#define PCMS_FIELD_DETAIL_BOUND_COORDINATE_MAP_HPP

#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include <Kokkos_Core.hpp>
#include <array>

namespace pcms::detail
{

/// @return J(p, j, i) = d x_j / d xi_i, the Jacobian of the map at the bound
///         points (xi: source coordinates, x: mapped coordinates),
///         [points][target dimension][source dimension]
[[nodiscard]] View<3, const Real, DeviceMemorySpace> Jacobian(
  const BoundCoordinateMap& map);

/// @return J^-1 at the bound points, [points][source dimension][target
///         dimension]; empty unless J is square
[[nodiscard]] View<3, const Real, DeviceMemorySpace> JacobianInverse(
  const BoundCoordinateMap& map);

/// @return J and J^-1 at the bound points, shared, not copied
[[nodiscard]] std::array<Kokkos::View<const Real***, DeviceMemorySpace>, 2>
Jacobians(const BoundCoordinateMap& map);

/// @return the mapped points, shared, not copied
[[nodiscard]] Kokkos::View<const Real**, DeviceMemorySpace> Mapped(
  const BoundCoordinateMap& map);

} // namespace pcms::detail

#endif // PCMS_FIELD_DETAIL_BOUND_COORDINATE_MAP_HPP
