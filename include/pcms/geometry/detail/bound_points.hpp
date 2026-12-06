// Part of pcms/geometry/bound_points.hpp, which includes it after declaring
// BoundPoints and before defining it.
#include "pcms/geometry/bound_points.hpp"
#ifndef PCMS_GEOMETRY_DETAIL_BOUND_POINTS_HPP
#define PCMS_GEOMETRY_DETAIL_BOUND_POINTS_HPP

#include <Kokkos_Core.hpp>
#include "pcms/field/value_view.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/detail/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <cstddef>
#include <initializer_list>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

namespace pcms::detail
{

struct ValueConversion;

/// @return the geometries `bound` was bound on above the one that located
///         its points, top first
[[nodiscard]] const std::vector<BindLevel>& Levels(
  const BoundPoints& bound) noexcept;

/// @return the geometry that located the points of `bound`
[[nodiscard]] const Geometry& LeafGeometry(const BoundPoints& bound) noexcept;

/// @brief The conversions, one per level, of values in `in` at the points of
///        `bound` to `out`: from the deepest level whose system is that of
///        `in` up to the highest whose system is that of `out`.
/// @throws pcms_error if `out` cannot be reached from `in`
[[nodiscard]] std::vector<ValueConversion> PlanConversion(
  const BoundPoints& bound, const ValueBasis& in, const ValueBasis& out);

/// @brief Re-expresses `in` in the basis of `out` at the found points of
///        `bound`; the rows of the missing points are not written.
/// @param in values in the coordinate system of a level of `bound`,
/// [NumPoints()][blocks of the components of a value]
/// @param out [NumPoints()][as many blocks]; may be `in`'s storage when
///        both have as many components
/// @throws pcms_error if the basis of `out` cannot be reached from that of
///         `in` or the shapes differ
void ConvertValues(const BoundPoints& bound,
                   ValueView<const Real, DeviceMemorySpace> in,
                   ValueView<Real, DeviceMemorySpace> out);

/// @brief The transpose of ConvertValues from the basis of `in_side` to that
///        of `out_side`, under the plain pairing of values (sum over the
///        components): <A x, y> = <x, A^T y>.
/// @throws pcms_error as ConvertValues
void ConvertValuesTranspose(const BoundPoints& bound,
                            ValueView<const Real, DeviceMemorySpace> out_side,
                            ValueView<Real, DeviceMemorySpace> in_side);

/// @brief The Levi-Civita connection of the coordinate system of the geometry
///        that located the points of a BoundPoints, at every point.
struct BoundConnection
{
  /// sqrt(g_kk)(p, k), a zero factor taken as 1
  Kokkos::View<const Real**, DeviceMemorySpace> scale;
  /// Gamma^k_ij at (p, k, i, j); empty where the connection is zero
  Kokkos::View<const Real****, DeviceMemorySpace> christoffel;
};

/// @return the connection at the points of `bound`, in the coordinate system
///         of LeafGeometry(bound); without scale factors if it is zero
/// @throws pcms_error if the connection of that system is not implemented
[[nodiscard]] BoundConnection Connection(const BoundPoints& bound);

/// @brief Moves coordinate `axis` of the finite points outside
///        [start, start + length] by whole lengths into [start, start +
///        length).
void ReduceAxis(Rank2View<Real, DeviceMemorySpace> points, int axis, Real start,
                Real length);

/// @brief Makes `storage` hold at least `rows` entries, reallocating it,
///        uninitialized, when it does not; the first `rows` are then the ones
///        in use.
/// @param label label of a reallocated view
template <typename T>
void ReserveRows(Kokkos::View<T*, DeviceMemorySpace>& storage,
                 const std::string& label, std::size_t rows)
{
  if (storage.extent(0) < rows) {
    storage = Kokkos::View<T*, DeviceMemorySpace>(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, label), rows);
  }
}

/// @brief Makes `storage` hold at least `rows` rows of `cols` columns, as the
///        rank-1 overload.
///
/// The first rows of a taller view are a padded view on a LayoutLeft memory
/// space (the default on GPUs), which the conversions to mdspan do not
/// honour, so there a view is reused only for as many rows as it has.
template <typename T>
void ReserveRows(Kokkos::View<T**, DeviceMemorySpace>& storage,
                 const std::string& label, std::size_t rows, std::size_t cols)
{
  constexpr bool rows_contiguous =
    std::is_same_v<typename Kokkos::View<T**, DeviceMemorySpace>::array_layout,
                   Kokkos::LayoutRight>;
  if (storage.extent(0) < rows || storage.extent(1) != cols ||
      (!rows_contiguous && storage.extent(0) != rows)) {
    storage = Kokkos::View<T**, DeviceMemorySpace>(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, label), rows, cols);
  }
}

/// @brief The mask of the `n` points that are in none of the missing lists.
[[nodiscard]] inline Kokkos::View<bool*, DeviceMemorySpace> FoundMask(
  LO n,
  std::initializer_list<Kokkos::View<const LO*, DeviceMemorySpace>> missing)
{
  Kokkos::View<bool*, DeviceMemorySpace> found("found_mask", n);
  Kokkos::deep_copy(found, true);
  for (const auto& list : missing) {
    ForEach(
      "pcms::detail::FoundMask", static_cast<LO>(list.extent(0)),
      KOKKOS_LAMBDA(const LO i) { found(list(i)) = false; });
  }
  return found;
}

/// @brief The metric g of a coordinate system at points, with what the value
///        conversions derive from it: g^-1 and the scale factors sqrt(g_kk)
///        and sqrt(g^kk), a zero diagonal entry of g taken as 1.
struct MetricFactors
{
  /// g(p, a, b), not owned
  View<3, const Real, DeviceMemorySpace, Kokkos::layout_stride> metric;
  /// [points][dim][dim]
  Kokkos::View<const Real***, DeviceMemorySpace> inverse;
  /// [points][dim]
  Kokkos::View<const Real**, DeviceMemorySpace> scale;
  /// [points][dim]
  Kokkos::View<const Real**, DeviceMemorySpace> dual_scale;
};

/// @brief The factors of `metric`, [points][dim][dim], which must outlive
///        them.
[[nodiscard]] MetricFactors ComputeMetricFactors(
  View<3, const Real, DeviceMemorySpace, Kokkos::layout_stride> metric);

} // namespace pcms::detail

#endif // PCMS_GEOMETRY_DETAIL_BOUND_POINTS_HPP
