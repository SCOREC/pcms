#ifndef PCMS_FIELD_COORDINATE_MAP_HPP
#define PCMS_FIELD_COORDINATE_MAP_HPP

#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/coordinate_view.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include <Kokkos_Core.hpp>
#include <memory>
#include <type_traits>

namespace pcms
{

class BoundCoordinateMap;
class CoordinateMap;
template <typename T>
class Function; // pcms/field/field.hpp

} // namespace pcms

#include "pcms/field/detail/bound_coordinate_map.hpp"

namespace pcms
{

// A CoordinateMap bound to one query point set. Bind performs every per-point
// computation the map needs: the mapped coordinates and the map's Jacobian
// there, and its inverse when it is square. One bound map serves every field
// evaluated at that point set.
class BoundCoordinateMap final
{
public:
  /// @param system the map's target coordinate system
  /// @param mapped the query points in `system`, [points][target dimension]
  /// @param jacobian the Jacobian there, [points][target dimension][source
  ///        dimension]
  /// @throws pcms_error if the extents do not match
  BoundCoordinateMap(std::shared_ptr<const CoordinateSystem> system,
                     Kokkos::View<Real**, DeviceMemorySpace> mapped,
                     Kokkos::View<Real***, DeviceMemorySpace> jacobian);

  /// Query points expressed in the map's target coordinate system.
  [[nodiscard]] CoordinateView<DeviceMemorySpace> MappedPoints() const;

  /// @return the map this is a binding of; set by CoordinateMap::Bind
  [[nodiscard]] const std::shared_ptr<const CoordinateMap>& GetCoordinateMap()
    const noexcept
  {
    return map_;
  }

  [[nodiscard]] LO NumPoints() const noexcept
  {
    return static_cast<LO>(mapped_.extent(0));
  }

  BoundCoordinateMap(const BoundCoordinateMap&) = delete;
  BoundCoordinateMap& operator=(const BoundCoordinateMap&) = delete;

private:
  friend class CoordinateMap;
  friend View<3, const Real, DeviceMemorySpace> detail::Jacobian(
    const BoundCoordinateMap& map);
  friend View<3, const Real, DeviceMemorySpace> detail::JacobianInverse(
    const BoundCoordinateMap& map);
  friend Kokkos::View<const Real**, DeviceMemorySpace> detail::Mapped(
    const BoundCoordinateMap& map);
  friend std::array<Kokkos::View<const Real***, DeviceMemorySpace>, 2>
  detail::Jacobians(const BoundCoordinateMap& map);

  std::shared_ptr<const CoordinateMap> map_;
  std::shared_ptr<const CoordinateSystem> system_;
  Kokkos::View<Real**, DeviceMemorySpace> mapped_;
  Kokkos::View<Real***, DeviceMemorySpace> jacobian_;
  Kokkos::View<Real***, DeviceMemorySpace> jacobian_inverse_;
};

inline View<3, const Real, DeviceMemorySpace> detail::Jacobian(
  const BoundCoordinateMap& map)
{
  const auto& j = map.jacobian_;
  return View<3, const Real, DeviceMemorySpace>(j.data(), j.extent(0),
                                                j.extent(1), j.extent(2));
}

inline View<3, const Real, DeviceMemorySpace> detail::JacobianInverse(
  const BoundCoordinateMap& map)
{
  const auto& j = map.jacobian_inverse_;
  return View<3, const Real, DeviceMemorySpace>(j.data(), j.extent(0),
                                                j.extent(1), j.extent(2));
}

inline std::array<Kokkos::View<const Real***, DeviceMemorySpace>, 2>
detail::Jacobians(const BoundCoordinateMap& map)
{
  return {map.jacobian_, map.jacobian_inverse_};
}

inline Kokkos::View<const Real**, DeviceMemorySpace> detail::Mapped(
  const BoundCoordinateMap& map)
{
  return map.mapped_;
}

/// @brief A map between coordinate systems; owned by a std::shared_ptr (its
///        bindings refer to it).
class CoordinateMap : public std::enable_shared_from_this<CoordinateMap>
{
public:
  [[nodiscard]] const std::shared_ptr<const CoordinateSystem>&
  GetSourceCoordinateSystem() const noexcept
  {
    return source_;
  }
  [[nodiscard]] const std::shared_ptr<const CoordinateSystem>&
  GetTargetCoordinateSystem() const noexcept
  {
    return target_;
  }

  /// Performs every per-point computation for `query_points`, which must be in
  /// this map's source coordinate system: the mapped points and the Jacobian.
  /// The returned
  /// object owns its results and is complete on return, so `query_points`
  /// may be released.
  /// @throws pcms_error if the map is not owned by a std::shared_ptr
  [[nodiscard]] std::unique_ptr<BoundCoordinateMap> Bind(
    const CoordinateView<DeviceMemorySpace>& query_points) const;

  virtual ~CoordinateMap() = default;

protected:
  CoordinateMap(std::shared_ptr<const CoordinateSystem> source,
                std::shared_ptr<const CoordinateSystem> target);

  /// Binds `query_points`, already checked to be in the source coordinate
  /// system. May leave kernels in flight; Bind fences after it returns.
  [[nodiscard]] virtual std::unique_ptr<BoundCoordinateMap> BindImpl(
    const CoordinateView<DeviceMemorySpace>& query_points) const = 0;

private:
  std::shared_ptr<const CoordinateSystem> source_;
  std::shared_ptr<const CoordinateSystem> target_;
};

/// @brief A coordinate map given by a kernel that writes the image of a point
///        and the Jacobian there: the way to write a closed-form map between
///        coordinate systems.
///
/// `kernel` is a copyable functor with
/// `KOKKOS_FUNCTION void operator()(const Kokkos::Array<Real, S>& x,
/// Kokkos::Array<Real, T>& out, Kokkos::Array<Real, T * S>& jacobian) const`,
/// with jacobian[S * j + i] = d out_j / d x_i.
/// @tparam S the dimension of `source`
/// @tparam T the dimension of `target`
/// @throws pcms_error if a system is null or its dimension is not S or T
template <int S, int T, typename Kernel>
[[nodiscard]] std::shared_ptr<const CoordinateMap> CreateCoordinateMap(
  std::shared_ptr<const CoordinateSystem> source,
  std::shared_ptr<const CoordinateSystem> target, Kernel kernel);

/// Map from Cartesian (x, y, z) to cylindrical (R, theta, Z) points, so values
/// run the other way: a field stored in cylindrical components is re-expressed
/// in Cartesian ones. On the axis (R = 0) theta is atan2(0, 0) and the
/// components are those of the frame of that angle.
[[nodiscard]] std::shared_ptr<const CoordinateMap>
CreateCartesianToCylindrical();

/// Map from cylindrical (R, theta, Z) to Cartesian (x, y, z) points.
[[nodiscard]] std::shared_ptr<const CoordinateMap>
CreateCylindricalToCartesian();

/// @brief The map that inserts coordinate `axis` of `target`, fixed at
///        `value`, among the coordinates of `source`, e.g. (R, Z) ->
///        (R, theta0, Z) from CylindricalRZ to CylindricalRThetaZ with axis 1.
///
/// Scalars and covectors pass (covectors by J^T); vectors would need the
/// inverse of its rectangular Jacobian and are refused.
/// @throws pcms_error if a system is null, dim(target) != dim(source) + 1,
///         dim(target) > 3, or `axis` is not a coordinate of `target`
[[nodiscard]] std::shared_ptr<const CoordinateMap> CreateCoordinateEmbedding(
  std::shared_ptr<const CoordinateSystem> source,
  std::shared_ptr<const CoordinateSystem> target, int axis, Real value);

/// @brief The coordinate map of a position Function: x(xi) = position(xi),
///        from the coordinate system of the position's (parameter) geometry to
///        the coordinate system of its ValueBasis::Coordinates basis.
///
/// Bind evaluates the position and its CovariantDerivative at the parameter
/// points (no inverse): the mapped points and the Jacobian J(p, j, i) = d x_j /
/// d xi_i.
/// @param position a Function with a ValueBasis::Coordinates basis, of a space
///        whose evaluator supports CovariantDerivative
/// @throws pcms_error if the position is null, its values are not
///         coordinates or its space has no CovariantDerivative
[[nodiscard]] std::shared_ptr<const CoordinateMap> CreateCoordinateMap(
  std::shared_ptr<const Function<Real>> position);

} // namespace pcms

#include "pcms/field/detail/coordinate_map.hpp"

namespace pcms
{

template <int S, int T, typename Kernel>
std::shared_ptr<const CoordinateMap> CreateCoordinateMap(
  std::shared_ptr<const CoordinateSystem> source,
  std::shared_ptr<const CoordinateSystem> target, Kernel kernel)
{
  static_assert(
    S > 0 && T > 0 &&
      std::is_invocable_v<
        const Kernel&, const Kokkos::Array<Real, S>&, Kokkos::Array<Real, T>&,
        Kokkos::Array<Real, static_cast<std::size_t>(T) * S>&>,
    "CreateCoordinateMap<S, T>: the kernel must take (const "
    "Kokkos::Array<Real, S>&, Kokkos::Array<Real, T>&, "
    "Kokkos::Array<Real, T * S>&)");
  return std::make_shared<const detail::KernelMap<Kernel, S, T>>(
    std::move(source), std::move(target), std::move(kernel));
}

} // namespace pcms

#endif // PCMS_FIELD_COORDINATE_MAP_HPP
