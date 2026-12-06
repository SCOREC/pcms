#ifndef PCMS_GEOMETRY_GEOMETRY_HPP
#define PCMS_GEOMETRY_GEOMETRY_HPP

#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/coordinate_view.hpp"
#include "pcms/field/out_of_bounds_policy.hpp"
#include "pcms/geometry/bound_points.hpp"
#include "pcms/geometry/quadrature.hpp"
#include "pcms/geometry/supports.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include "pcms/utility/uniform_grid.hpp"
#include <Kokkos_Core.hpp>
#include <memory>
#include <span>
#include <string>

namespace pcms
{

class CoordinateMap;       // pcms/field/coordinate_map.hpp
class FieldLayout;         // pcms/field/field_layout.hpp
class DistributedGeometry; // src/pcms/geometry/distributed_geometry.hpp

/// @brief Options of the containing-cell search a geometry builds.
struct SearchOptions
{
  /// grid divisions per axis; 0 derives them from the element count
  int divisions = 0;
  Real tolerance = 1e-12;
};

/// @brief Options of Geometry::Neighbourhood.
struct NeighbourhoodOptions
{
  Real radius = 0.5;
  int min_supports = 10;
  /// upper bound of the supports of the mesh-adjacency search; 0 means the
  /// kind's own bound, 3 * min_supports, which is the only one supported yet
  /// (the kinds throw otherwise)
  int max_supports = 0;
  bool adapt_radius = true;
};

/// @brief The coordinate function of a set of entities (a mesh, a grid, a
///        point cloud) and its inverse.
///
/// A Geometry has a native coordinate system and the search that locates
/// physical points among its entities; the geometric factors at located
/// points (metric, volume factor) are the bound points' (BoundPoints::Metric,
/// BoundPoints::VolumeFactor). Function spaces are created on a geometry, and
/// their layouts carry it
/// (FieldLayout::GetGeometry); Bind produces BoundPoints every space on the
/// geometry accepts.
///
/// Lifetime: BoundPoints and the spaces created on a geometry hold it by
/// std::shared_ptr, so it outlives them; what the geometry refers to (e.g. a
/// mesh) must outlive the geometry. A BoundPoints is immutable and
/// stays valid after later binds on the same geometry; evaluators hold their
/// BoundPoints. Bind uses shared_from_this(), so a geometry must be owned by
/// a std::shared_ptr (create it with the kind's factory:
/// uniform_grid::CreateGeometry, point_cloud::CreateGeometry or
/// omega_h::CreateGeometry). Spaces and layouts are on the same
/// entities when they are on the same Geometry object: OwnerHints name entities
/// by the geometry's identity. A kind's factory (CreateGeometry, ...)
/// returns the most specific type it knows, as a pointer to const since a
/// geometry is immutable once built; more generally, a factory returns a
/// pointer to const for a type with no non-const public member (geometries and
/// function spaces), the object being constructed non-const.
class Geometry : public std::enable_shared_from_this<Geometry>
{
public:
  virtual ~Geometry() noexcept = default;
  Geometry(const Geometry&) = delete;
  Geometry& operator=(const Geometry&) = delete;

  /// @return the native coordinate system: Bind takes points in it
  [[nodiscard]] virtual const std::shared_ptr<const CoordinateSystem>&
  GetCoordinateSystem() const noexcept = 0;

  /// @return the map from the geometry's parameter system to its coordinate
  ///         system, or null; Bind through it locates the points directly
  [[nodiscard]] virtual std::shared_ptr<const CoordinateMap> GetParameterMap()
    const noexcept
  {
    return nullptr;
  }

  /// @return whether Bind accepts OutOfBoundsMode::NEAREST_BOUNDARY
  [[nodiscard]] virtual bool SupportsNearestBoundary() const noexcept
  {
    return false;
  }

  /// @brief Localizes physical query points, reduced into the geometry's
  ///        domain along the periodic axes of its coordinate system.
  /// @param coords query points, in GetCoordinateSystem() or, for a geometry
  ///        with a parameter map, in its source system (located without a
  ///        search); may be released after
  /// @param policy what to do with points outside the geometry
  /// @return BoundPoints for the evaluator sources on this geometry
  /// @throws pcms_error if the query coordinate system is not
  ///         GetCoordinateSystem() (points in another system are bound on a
  ///         mapped space's geometry, CreateMappedSpace), or the policy is
  ///         NEAREST_BOUNDARY and SupportsNearestBoundary() is false, or the
  ///         policy is ERROR and a point is outside
  [[nodiscard]] std::shared_ptr<const BoundPoints> Bind(
    CoordinateView<DeviceMemorySpace> coords,
    OutOfBoundsPolicy policy = {}) const;

  /// @brief Bind for points with claimed owners, e.g. points generated in the
  ///        elements of this geometry.
  /// @param coords query points, as for the coordinates overload
  /// @param owners the claimed owner of each query point, to start from
  ///        instead of searching for it (a cell hint on a mesh; vertex and cell
  ///        hints for the supports of a reconstruction geometry); ignored if
  ///        it names another geometry or is not one entity per point. The kind
  ///        verifies the hint, see OwnerHints: a wrong one costs a search for
  ///        that point, and hinted points that lie outside the geometry are
  ///        missing, so the out-of-bounds policy applies to them as to any
  ///        other.
  /// @throws pcms_error as the coordinates overload, or if a used hint names
  ///         an entity the geometry does not have
  /// @param policy what to do with points outside the geometry
  [[nodiscard]] std::shared_ptr<const BoundPoints> Bind(
    CoordinateView<DeviceMemorySpace> coords, const OwnerHints& owners,
    OutOfBoundsPolicy policy = {}) const;

  /// @return whether `owners` is a hint Bind uses for `num_points` points: one
  ///         entity per point, naming this geometry (OwnerHints::Names). A
  ///         geometry built on the entities of another (a point cloud over a
  ///         mesh's entities) also takes hints that name that one.
  [[nodiscard]] virtual bool TakesHints(const OwnerHints& owners,
                                        LO num_points) const noexcept
  {
    return owners.Names(*this, num_points);
  }

  /// @brief Localizes new query points in place of `previous`, a BoundPoints
  ///        of this geometry, with its policy.
  ///
  /// When nothing else holds `previous` (its shared_ptr and every Kokkos view
  /// it owns are uniquely held) its storage is reused, so a loop that
  /// releases its evaluators before each call reallocates none of the bound
  /// source's arrays in steady state when the point count does not grow (the
  /// kind's search may still allocate temporaries); otherwise this is an
  /// ordinary Bind. An mdspan taken from a bound source is valid while a
  /// reference to that source is held, as always.
  /// @param previous BoundPoints of this geometry; consumed
  /// @param coords query points, in the coordinate system Bind took them in
  /// @return the BoundPoints of `coords`: `previous`, reused, or a new one
  /// @throws pcms_error if `previous` is null or belongs to another geometry,
  ///         or as Bind
  [[nodiscard]] std::shared_ptr<const BoundPoints> Rebind(
    std::shared_ptr<const BoundPoints> previous,
    CoordinateView<DeviceMemorySpace> coords) const;

  /// @brief Support sets of query points among this geometry's sites, for
  ///        reconstruction spaces.
  /// @throws pcms_error unless the kind overrides it, or if the kind cannot
  ///         measure distances in the coordinate system, or
  ///         `options.max_supports` is neither 0 nor
  ///         3 * `options.min_supports` (other bounds are not honoured yet)
  /// @param site_dim the dimension of the entities whose coordinates are the
  ///        sites: 0 for a mesh's vertices, its dimension for its cell
  ///        centroids; the kinds that do not search among the entities of
  ///        their geometry (a point cloud, whose sites are its site layout's)
  ///        ignore it
  /// @param owners the claimed owner of each query point, as for Bind: the
  ///        kinds with an adjacency search start their search for the point
  ///        there (a vertex hint starts from an element around the vertex);
  ///        verified, so a wrong hint gives the supports of the unhinted
  ///        search
  [[nodiscard]] virtual SupportResults Neighbourhood(
    CoordinateView<DeviceMemorySpace> coords, int site_dim,
    const NeighbourhoodOptions& options, const OwnerHints& owners = {}) const;

protected:
  Geometry() = default;

  /// @param request points to locate, already checked to be in
  ///        GetCoordinateSystem(), with the levels above
  /// @return the BoundPoints of the kind, or of the geometry it forwards to
  [[nodiscard]] virtual std::shared_ptr<BoundPoints> BindImpl(
    const BindRequest& request) const = 0;

  /// @brief The metric and volume factor at `bound`'s points in this
  ///        geometry's parameter coordinates, when they are not its coordinate
  ///        system's.
  /// @return null (default) for the coordinate system's
  [[nodiscard]] virtual std::unique_ptr<BoundCoordinateSystem> ParameterMetric(
    const BoundPoints& /*bound*/) const
  {
    return nullptr;
  }

  /// @brief Binds `request` on `inner`: a geometry over another forwards its
  ///        mapped points there, with its level appended.
  [[nodiscard]] static std::shared_ptr<BoundPoints> Forward(
    const Geometry& inner, BindRequest request);

  /// @brief Quadrature over this geometry's cells by `rule`
  ///        (CreateGaussQuadrature, CreateMonteCarloQuadrature).
  /// @return points generated in the cells, bound without a search, and
  ///         their weights
  /// @throws pcms_error unless the kind overrides it for the rule, or if it
  ///         cannot generate the rule
  [[nodiscard]] virtual Quadrature CreateQuadrature(
    const detail::QuadratureRule& rule) const;

  /// @return the lower end of the geometry along `axis`: Bind moves points
  ///         outside [start, start + length] along a periodic axis
  ///         into [start, start + length)
  /// @throws pcms_error unless the kind overrides it
  [[nodiscard]] virtual Real DomainStart(int axis) const;

  /// @brief Replaces each value by its sum over the ranks the entities are
  ///        partitioned over. Collective; a single rank unless the kind
  ///        overrides it.
  virtual void SumOverRanks(std::span<Real> /*values*/) const {}

  /// @brief Replaces each value by its maximum over the ranks the entities are
  ///        partitioned over. Collective; a single rank unless the kind
  ///        overrides it.
  virtual void MaxOverRanks(std::span<Real> /*values*/) const {}

  /// @return the kind's name and version in a description
  /// @throws pcms_error unless the kind is describable
  [[nodiscard]] virtual detail::DescriptionKind DescribedKind() const;

  /// @brief Writes the arguments the geometry was created with
  /// @throws pcms_error unless the kind is describable
  virtual void Describe(detail::DescriptionWriter& writer) const;

private:
  friend class BoundPoints;
  friend class DistributedGeometry;
  friend struct detail::DescriptionAccess;
  friend Quadrature detail::CreateQuadrature(
    const Geometry& geometry, const detail::QuadratureRule& rule);
  friend void detail::SumOverRanks(const Geometry& geometry,
                                   std::span<Real> values);
  friend void detail::MaxOverRanks(const Geometry& geometry,
                                   std::span<Real> values);

  // creates the passkey of BoundPoints::Rebind
  struct RebindKey : BoundPoints::RebindKey
  {
    RebindKey() = default;
  };
};

} // namespace pcms

#include "pcms/geometry/detail/geometry.hpp"

#endif // PCMS_GEOMETRY_GEOMETRY_HPP
