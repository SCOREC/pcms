#ifndef PCMS_GEOMETRY_BOUND_SOURCE_HPP
#define PCMS_GEOMETRY_BOUND_SOURCE_HPP

#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/coordinate_view.hpp"
#include "pcms/field/out_of_bounds_policy.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <array>
#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <type_traits>
#include <vector>

namespace pcms
{
class BoundPoints;
struct BindLevel;
class Geometry;
} // namespace pcms

#include "pcms/geometry/detail/bound_points.hpp"

namespace pcms
{

/// @brief Claimed owners of the query points: entities of a geometry the
///        points are believed to lie in, to start a bind or neighbourhood
///        search from them instead of from scratch.
///
/// A hint is a guess the kind verifies, never a fact it trusts: the kind
/// checks that the point lies in (or at) the claimed entity and otherwise
/// searches for that point as if it had no hint, so a wrong or stale hint
/// costs a search for that point and never changes the result; hinted points
/// can be missing (outside the geometry), and the out-of-bounds policy applies
/// to them like to any other. The ids are checked to be entities of the
/// geometry, which throws if one is not.
struct OwnerHints
{
  /// geometry whose entities `entities` are; a hint for another geometry is
  /// ignored
  std::shared_ptr<const Geometry> geometry;
  /// the geometry's top dimension for "point i is in cell entities(i)", 0 for
  /// "point i is at vertex entities(i)"
  int entity_dim = -1;
  /// one entity per query point; empty means no hint
  Kokkos::View<const LO*, DeviceMemorySpace> entities;

  /// @return whether this names, on the geometry `on`, an entity for each of
  ///         `num_points` points
  [[nodiscard]] bool Names(const Geometry& on, LO num_points) const noexcept
  {
    return geometry.get() == &on && num_points > 0 &&
           static_cast<LO>(entities.extent(0)) == num_points;
  }
};

/// @brief A geometry the points were bound on above the geometry that
///        locates them (a mapped or embedded geometry), and the map from its
///        system to the next one down.
struct BindLevel
{
  std::shared_ptr<const Geometry> geometry;
  /// J = d inner / d this level's coordinates, and J^-1; each empty where not
  /// defined
  Kokkos::View<const Real***, DeviceMemorySpace> jacobian;
  Kokkos::View<const Real***, DeviceMemorySpace> jacobian_inverse;
  /// the points in this level's system, if the level keeps them
  Kokkos::View<const Real**, DeviceMemorySpace> points;
};

/// @brief What Geometry::Bind hands to BindImpl.
struct BindRequest
{
  /// the query points as given to Bind; may be released after BindImpl
  /// returns
  CoordinateView<DeviceMemorySpace> query_coords;
  /// out-of-bounds policy of the evaluators created from the BoundPoints
  OutOfBoundsPolicy policy;
  /// the claimed owner of each point, from the caller, when it names entities
  /// of this geometry; otherwise empty, and the kind searches
  OwnerHints owners;
  /// the geometries above this one, top first
  std::vector<BindLevel> levels;
  /// which points the levels above found; empty if all
  Kokkos::View<const bool*, DeviceMemorySpace> found;
  /// a BoundPoints of this geometry's chain to rebind in place, or null
  std::shared_ptr<const BoundPoints> previous;
};

/// @brief A set of query points localized on a geometry.
///
/// Created by Geometry::Bind by the geometry that locates the points (the
/// leaf); a geometry over another (mapped, embedded) maps the points and
/// binds them on it, adding a level. Valid for the evaluator sources on any
/// geometry of the chain, and stays valid after later binds on them. Immutable
/// while it is shared: Geometry::Rebind reuses the storage of a BoundPoints
/// only when nothing else refers to it. It is shared by every evaluator created
/// from it; evaluators that share a bound source must not be evaluated
/// concurrently.
///
/// The arrays are allocated with a capacity, the number of points of the
/// largest bind they have held, and the accessors return the views of their
/// first NumPoints() (or found, or missing) entries.
class BoundPoints : public std::enable_shared_from_this<BoundPoints>
{
public:
  /// @return the geometry the points were bound on (the top of the chain;
  ///         detail::LeafGeometry is the one that located them)
  [[nodiscard]] const std::shared_ptr<const Geometry>& GetGeometry()
    const noexcept
  {
    return levels_.empty() ? geometry_ : levels_.front().geometry;
  }

  /// @return number of bound query points
  [[nodiscard]] LO NumPoints() const noexcept { return num_points_; }

  /// @return out-of-bounds policy of the evaluators created from this source
  [[nodiscard]] const OutOfBoundsPolicy& Policy() const noexcept
  {
    return policy_;
  }

  /// @return coordinate system of the query points: GetGeometry()'s
  [[nodiscard]] const std::shared_ptr<const CoordinateSystem>&
  GetCoordinateSystem() const noexcept;

  /// @return the bound points, in GetCoordinateSystem(), reduced into the
  ///         domain of the geometry that keeps them along its periodic axes
  /// @throws pcms_error for a bind through a map, which does not keep them
  [[nodiscard]] CoordinateView<DeviceMemorySpace> LocatedPoints() const;

  /// @return g(p, a, b), the metric of the geometry at each point in its
  ///         parameter coordinates (its coordinate system's own unless the
  ///         geometry is embedded), including the coordinate system's metric;
  ///         computed on first use
  /// @throws pcms_error if the geometry's coordinate system has no metric and
  ///         the kind provides none
  [[nodiscard]] BoundCoordinateSystem::MetricView Metric() const;

  /// @return the physical volume per unit of parameter volume at each point
  /// @throws pcms_error as Metric()
  [[nodiscard]] BoundCoordinateSystem::FactorView VolumeFactor() const;

  /// @return indices of the query points the source evaluates, ascending
  [[nodiscard]] Kokkos::View<const LO*, DeviceMemorySpace> FoundPoints()
    const noexcept
  {
    return Kokkos::subview(point_indices_,
                           Kokkos::make_pair(LO{0}, num_found_));
  }

  /// @return indices of the query points the source does not evaluate,
  ///         ascending; their rows are filled in OutOfBoundsMode::FILL
  [[nodiscard]] Kokkos::View<const LO*, DeviceMemorySpace> MissingPoints()
    const noexcept
  {
    return Kokkos::subview(point_indices_,
                           Kokkos::make_pair(num_found_, num_points_));
  }

  /// @brief Passkey of Rebind: its constructor is protected, and only
  ///        Geometry derives the type that creates it.
  class RebindKey
  {
  protected:
    RebindKey() = default;
  };

  /// @brief Takes the points of a rebind into this source's storage (Reset)
  ///        and locates them (RebindImpl); Geometry::Rebind calls it when
  ///        nothing else refers to the source.
  void Rebind(RebindKey, const BindRequest& request);

  /// @return whether nothing outside this source holds one of its arrays
  [[nodiscard]] bool Unshared() const noexcept;

  virtual ~BoundPoints() noexcept = default;

  BoundPoints(const BoundPoints&) = delete;
  BoundPoints& operator=(const BoundPoints&) = delete;

protected:
  /// @brief Copies the request's query points and levels and reduces the
  ///        points into the geometry's domain; the points the levels found
  ///        count as found until SetFound is called.
  /// @param geometry geometry the points are localized on
  /// @param request query points, levels and out-of-bounds policy
  BoundPoints(std::shared_ptr<const Geometry> geometry,
              const BindRequest& request);

  /// @brief Records which query points the source evaluates.
  /// @param found per query point, whether the source evaluates it
  /// @throws pcms_error in OutOfBoundsMode::ERROR if a point is not found
  void SetFound(Kokkos::View<const bool*, DeviceMemorySpace> found);

  /// @brief Takes the points of a rebind, as the constructor does, into the
  ///        storage of this source when they fit in its capacity.
  void Reset(const BindRequest& request);

  /// @return the points in this geometry's system
  // this is a HACK until we cleanup a bunch of internal APIs to not take kokkos
  // views
  [[nodiscard]] Kokkos::View<const Real**, DeviceMemorySpace>
  LocatedPointValues() const noexcept;

  /// @brief Locates LocatedPointValues() again after Reset, reusing the
  ///        kind's arrays when they have room for the points, and calls
  ///        SetFound (unless every point is found).
  virtual void RebindImpl() = 0;

  /// @return whether nothing outside this source holds one of the kind's
  ///         arrays, e.g. whether each Kokkos view's use_count() is 1; a kind
  ///         that reassigns its arrays in RebindImpl, rather than writing
  ///         them, need not override it
  [[nodiscard]] virtual bool UnsharedImpl() const noexcept { return true; }

private:
  friend const std::vector<BindLevel>& detail::Levels(
    const BoundPoints& bound) noexcept;
  friend const Geometry& detail::LeafGeometry(
    const BoundPoints& bound) noexcept;
  friend std::vector<detail::ValueConversion> detail::PlanConversion(
    const BoundPoints& bound, const ValueBasis& in, const ValueBasis& out);
  friend void detail::ConvertValues(const BoundPoints& bound,
                                    ValueView<const Real, DeviceMemorySpace> in,
                                    ValueView<Real, DeviceMemorySpace> out);
  friend detail::BoundConnection detail::Connection(const BoundPoints& bound);
  friend void detail::ConvertValuesTranspose(
    const BoundPoints& bound, ValueView<const Real, DeviceMemorySpace> out_side,
    ValueView<Real, DeviceMemorySpace> in_side);

  // a metric at the points and the factors derived from it
  struct ChartMetric
  {
    std::unique_ptr<BoundCoordinateSystem> system;
    std::optional<detail::MetricFactors> factors;
  };

  // the system of level `level` (levels_.size(): this geometry's)
  [[nodiscard]] const CoordinateSystem& System(std::size_t level) const;

  // the deepest (else shallowest) level whose system is `system`, or none
  [[nodiscard]] std::optional<std::size_t> Level(const CoordinateSystem& system,
                                                 bool deepest = true) const;

  // the metric of the system of `level`, built on first use
  [[nodiscard]] ChartMetric& Chart(std::size_t level) const;

  // the factors of Chart(level), built on first use
  [[nodiscard]] const detail::MetricFactors& Factors(std::size_t level) const;

  // detail::ConvertValues, or its transpose
  void Convert(const ValueBasis& in, const ValueBasis& out,
               Rank2View<const Real, DeviceMemorySpace> from,
               Rank2View<Real, DeviceMemorySpace> to, bool transpose) const;

  std::shared_ptr<const Geometry> geometry_;
  std::vector<BindLevel> levels_;
  OutOfBoundsPolicy policy_;
  LO num_points_ = 0;
  LO num_found_ = 0;
  Kokkos::View<Real**, DeviceMemorySpace> points_;
  // the levels' found mask, empty if all found
  Kokkos::View<const bool*, DeviceMemorySpace> levels_found_;
  // the found query points, ascending, followed by the missing ones
  Kokkos::View<LO*, DeviceMemorySpace> point_indices_;
  // per level, then this geometry's
  mutable std::vector<std::shared_ptr<ChartMetric>> charts_;
  // the top geometry's ParameterMetric, or Chart(0)
  mutable std::shared_ptr<ChartMetric> parameter_;
};

inline const std::vector<BindLevel>& detail::Levels(
  const BoundPoints& bound) noexcept
{
  return bound.levels_;
}

inline const Geometry& detail::LeafGeometry(const BoundPoints& bound) noexcept
{
  return *bound.geometry_;
}

} // namespace pcms

#endif // PCMS_GEOMETRY_BOUND_SOURCE_HPP
