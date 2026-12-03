#ifndef PCMS_FIELD_DETAIL_VALUE_TRANSFORM_HPP
#define PCMS_FIELD_DETAIL_VALUE_TRANSFORM_HPP

#include "pcms/field/value_view.hpp"
#include "pcms/geometry/bound_points.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <optional>

namespace pcms::detail
{

/// @brief The steps that re-express values in `in` in the basis `out` at
///        bound points, applied in the order of the members.
///
/// At a point where a scale factor sqrt(g_ii) is zero (the axis R = 0 of the
/// cylindrical coordinate system), g_ii is taken as 1: a map whose Jacobian
/// there uses the same convention (the maps between coordinate systems do)
/// gives the components in the frame of the angle it assigned to the point.
struct ValueConversion
{
  ValueBasis in;
  ValueBasis out;
  /// physical to natural components in the system of `in`
  bool to_natural = false;
  /// from the located system to the query system: covectors by J^T, vectors
  /// by J^-1
  bool pull_back = false;
  /// vectors to covectors by g, covectors to vectors by g^-1, in the system
  /// of `out`
  bool flip = false;
  /// natural to physical components in the system of `out`
  bool to_physical = false;
  /// units of `in` to those of `out`: x scale + offset
  Real unit_scale = 1;
  Real unit_offset = 0;

  [[nodiscard]] bool Identity() const noexcept
  {
    return !to_natural && !pull_back && !flip && !to_physical &&
           unit_scale == 1 && unit_offset == 0;
  }
};

/// @brief The conversion of values in `in` at points located in `located`
///        to the basis `out`.
/// @param query the system of the level above `located`, or null
/// @throws pcms_error if `in` and `out` differ in rank or parity, have units
///         of different dimensions, are coordinates that differ, have rank
///         above 1, are in a system other than `located` and `query` (or
///         `out` is in `located` and `in` in `query`), are vectors through a
///         map whose Jacobian is not square, or need the metric of a system
///         that has none
[[nodiscard]] ValueConversion PlanConversion(const ValueBasis& in,
                                             const ValueBasis& out,
                                             const CoordinateSystem& located,
                                             const CoordinateSystem* query);

/// A Jacobian at points, J(p, j, i) = d x_j / d xi_i for a map xi -> x; a
/// stride of 0 along the points means the same matrix at every point.
using JacobianView =
  View<3, const Real, DeviceMemorySpace, Kokkos::layout_stride>;

/// The metric g(p, a, b) of a coordinate system at points.
using MetricView = BoundCoordinateSystem::MetricView;

/// @brief Applies `plan` at the rows `rows` (all rows if unset): out = A in,
///        or, if `transpose`, in = A^T out with `from` in the basis plan.out
///        and `to` in plan.in.
/// @param jacobian J(p, j, i) = d located_j / d query_i, if plan.pull_back
/// @param jacobian_inverse J^-1, if plan.pull_back with vectors
/// @param in_metric the metric of the system of plan.in, if plan.to_natural
/// @param out_metric the metric of the system of plan.out, if plan.flip or
///        plan.to_physical
/// @param from values, as many blocks of the components of a value as `to`;
///        `to` may be its storage when both have as many components
/// @throws pcms_error if the shapes do not match, or if `transpose` and the
///        units have an offset
void ApplyConversion(
  const ValueConversion& plan, JacobianView jacobian,
  JacobianView jacobian_inverse, const MetricFactors& in_metric,
  const MetricFactors& out_metric,
  std::optional<Kokkos::View<const LO*, DeviceMemorySpace>> rows,
  Rank2View<const Real, DeviceMemorySpace> from,
  Rank2View<Real, DeviceMemorySpace> to, bool transpose);

/// @return the inverses of the square matrices m(p, :, :), [points][dim][dim]
[[nodiscard]] Kokkos::View<Real***, DeviceMemorySpace> InvertMatrices(
  JacobianView m);

/// @brief The metric J^T G J that the map with Jacobian J pulls back from the
///        metric G at the images of the points.
/// @param jacobian J(p, j, i), [points][dim G][dim of the result]
/// @param metric G(p, j, k) at the images
/// @return [points][dim][dim]
[[nodiscard]] Kokkos::View<Real***, DeviceMemorySpace> PullbackMetric(
  JacobianView jacobian, MetricView metric);

} // namespace pcms::detail

#endif // PCMS_FIELD_DETAIL_VALUE_TRANSFORM_HPP
