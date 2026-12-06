#include "pcms/geometry/geometry.hpp"
#include "pcms/field/coordinate_map.hpp"
#include "pcms/geometry/distributed_geometry.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/memory_spaces.hpp"
#include <string>
#include <typeinfo>

namespace pcms
{
namespace
{

/// The checks Bind makes of the query coordinate system and the policy.
void CheckBindArguments(const Geometry& geometry,
                        const CoordinateView<DeviceMemorySpace>& coords,
                        const OutOfBoundsPolicy& policy)
{
  const auto& query_system = coords.GetCoordinateSystem();
  const auto& system = geometry.GetCoordinateSystem();
  const auto parameters = geometry.GetParameterMap();
  if (!pcms::detail::SameChart(*query_system, *system) &&
      (parameters == nullptr ||
       !pcms::detail::SameCoordinateSystem(
         query_system, parameters->GetSourceCoordinateSystem()))) {
    throw pcms_error("Geometry::Bind: the query coordinate system " +
                     pcms::detail::Label(*query_system) +
                     " is not the geometry's coordinate system " +
                     pcms::detail::Label(*system) +
                     " (nor one whose periods are multiples of the "
                     "geometry's); bind the geometry of a mapped space "
                     "(CreateMappedSpace) from one to the other");
  }
  if (policy.mode == OutOfBoundsMode::NEAREST_BOUNDARY &&
      !geometry.SupportsNearestBoundary()) {
    throw pcms_error("Geometry::Bind: this geometry does not support "
                     "OutOfBoundsMode::NEAREST_BOUNDARY");
  }
}

} // namespace

std::shared_ptr<const BoundPoints> Geometry::Bind(
  CoordinateView<DeviceMemorySpace> coords, OutOfBoundsPolicy policy) const
{
  return Bind(std::move(coords), OwnerHints{}, policy);
}

std::shared_ptr<const BoundPoints> Geometry::Bind(
  CoordinateView<DeviceMemorySpace> coords, const OwnerHints& owners,
  OutOfBoundsPolicy policy) const
{
  // a hint naming another geometry, or not one entity per point, is not one
  const OwnerHints hint =
    TakesHints(owners, static_cast<LO>(coords.GetValues().extent(0)))
      ? owners
      : OwnerHints{};
  return Forward(*this, BindRequest{std::move(coords), policy, hint});
}

std::shared_ptr<BoundPoints> Geometry::Forward(const Geometry& inner,
                                               BindRequest request)
{
  CheckBindArguments(inner, request.query_coords, request.policy);
  auto& previous = request.previous;
  if (previous != nullptr && &detail::LeafGeometry(*previous) == &inner) {
    // nothing else refers to `previous`, so writing it is not observable
    auto reused = std::const_pointer_cast<BoundPoints>(std::move(previous));
    reused->Rebind(RebindKey{}, request);
    return reused;
  }
  auto bound = inner.BindImpl(request);
  PCMS_ALWAYS_ASSERT(bound != nullptr);
  return bound;
}

std::shared_ptr<const BoundPoints> Geometry::Rebind(
  std::shared_ptr<const BoundPoints> previous,
  CoordinateView<DeviceMemorySpace> coords) const
{
  if (previous == nullptr) {
    throw pcms_error("Geometry::Rebind: the previous BoundPoints must not be "
                     "null");
  }
  if (previous->GetGeometry().get() != this) {
    throw pcms_error("Geometry::Rebind: the previous BoundPoints belongs to "
                     "another geometry");
  }
  const OutOfBoundsPolicy policy = previous->Policy();
  if (previous.use_count() != 1 || !previous->Unshared() ||
      !detail::RebindsInPlace(*previous)) {
    previous.reset();
  }
  return Forward(
    *this,
    BindRequest{std::move(coords), policy, {}, {}, {}, std::move(previous)});
}

SupportResults Geometry::Neighbourhood(CoordinateView<DeviceMemorySpace>, int,
                                       const NeighbourhoodOptions&,
                                       const OwnerHints&) const
{
  throw pcms_error("Geometry::Neighbourhood: this geometry has no "
                   "neighbourhood search");
}

Quadrature Geometry::CreateQuadrature(const detail::QuadratureRule&) const
{
  throw pcms_error("CreateQuadrature: this geometry has no quadrature of "
                   "that rule");
}

detail::DescriptionKind Geometry::DescribedKind() const
{
  throw pcms_error(std::string("Describe: the geometry kind ") +
                   typeid(*this).name() + " cannot be described");
}

void Geometry::Describe(detail::DescriptionWriter& /*writer*/) const
{
  throw pcms_error(std::string("Describe: the geometry kind ") +
                   typeid(*this).name() + " cannot be described");
}

Real Geometry::DomainStart(int) const
{
  throw pcms_error("Bind: this geometry kind does not support periodic "
                   "coordinate systems");
}

void detail::SumOverRanks(const Geometry& geometry, std::span<Real> values)
{
  geometry.SumOverRanks(values);
}

void detail::MaxOverRanks(const Geometry& geometry, std::span<Real> values)
{
  geometry.MaxOverRanks(values);
}

Quadrature detail::CreateQuadrature(const Geometry& geometry,
                                    const QuadratureRule& rule)
{
  return geometry.CreateQuadrature(rule);
}

Quadrature CreateGaussQuadrature(
  const std::shared_ptr<const Geometry>& geometry, int order)
{
  if (order < 0) {
    throw pcms_error("CreateGaussQuadrature: the order must not be negative");
  }
  return detail::CreateQuadrature(*geometry, detail::GaussRule{order});
}

Quadrature CreateMonteCarloQuadrature(
  const std::shared_ptr<const Geometry>& geometry, int samples_per_cell,
  std::uint64_t seed)
{
  if (samples_per_cell < 1) {
    throw pcms_error("CreateMonteCarloQuadrature: the samples per cell must "
                     "be positive");
  }
  return detail::CreateQuadrature(
    *geometry, detail::MonteCarloRule{samples_per_cell, seed});
}

Quadrature MapQuadrature(const std::shared_ptr<const Geometry>& geometry,
                         const Quadrature& quadrature)
{
  auto map = geometry->GetParameterMap();
  const auto points = quadrature.points->LocatedPoints();
  if (map == nullptr ||
      !pcms::detail::SameCoordinateSystem(points.GetCoordinateSystem(),
                                          map->GetSourceCoordinateSystem())) {
    throw pcms_error("MapQuadrature: the quadrature must be on the parameter "
                     "geometry of a geometry with a parameter map");
  }
  Kokkos::View<Real*, DeviceMemorySpace> weights(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "mapped_weights"),
    quadrature.weights.extent(0));
  Kokkos::deep_copy(weights, quadrature.weights);
  auto bound = geometry->Bind(points);
  detail::ScaleByVolumeFactor(weights, *bound);
  return Quadrature{std::move(bound), weights, {}, quadrature.degree};
}

void detail::CheckNeighbourhoodArguments(
  const Geometry& geometry, const CoordinateView<DeviceMemorySpace>& coords,
  const NeighbourhoodOptions& options, const std::string& caller)
{
  if (!pcms::detail::SameCoordinateSystem(coords.GetCoordinateSystem(),
                                          geometry.GetCoordinateSystem())) {
    throw pcms_error(caller + ": query coordinate system '" +
                     std::string(coords.GetCoordinateSystem()->Kind()) +
                     "' is not the geometry's coordinate system '" +
                     std::string(geometry.GetCoordinateSystem()->Kind()) + "'");
  }
  if (options.max_supports != 0 &&
      options.max_supports != 3 * options.min_supports) {
    throw pcms_error(caller + ": max_supports must be 0 or 3 * min_supports (" +
                     std::to_string(3 * options.min_supports) + "), got " +
                     std::to_string(options.max_supports) +
                     "; other bounds are not honoured yet");
  }
}

void detail::ScaleByVolumeFactor(Kokkos::View<Real*, DeviceMemorySpace> weights,
                                 const BoundPoints& bound)
{
  const auto volume = bound.VolumeFactor();
  pcms::detail::ForEach(
    "ScaleByVolumeFactor", static_cast<LO>(weights.extent(0)),
    KOKKOS_LAMBDA(const LO i) { weights(i) *= volume(i); });
  Kokkos::fence("ScaleByVolumeFactor");
}

Quadrature detail::BindQuadrature(
  const Geometry& geometry, const CoordinateView<DeviceMemorySpace>& points,
  Kokkos::View<Real*, DeviceMemorySpace> weights, const OwnerHints& owners)
{
  auto bound = geometry.Bind(points, owners);
  if (geometry.GetCoordinateSystem()->HasMetric()) {
    ScaleByVolumeFactor(weights, *bound);
  }
  return Quadrature{std::move(bound), weights, {}};
}

void detail::CheckEntityIds(Kokkos::View<const LO*, DeviceMemorySpace> ids,
                            LO num_entities, const std::string& caller,
                            const std::string& entity)
{
  LO min_id = 0;
  LO max_id = 0;
  Kokkos::parallel_reduce(
    "CheckEntityIds",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(
      0, static_cast<LO>(ids.extent(0))),
    KOKKOS_LAMBDA(const LO i, LO& lo, LO& hi) {
      lo = ids(i) < lo ? ids(i) : lo;
      hi = ids(i) > hi ? ids(i) : hi;
    },
    Kokkos::Min<LO>(min_id), Kokkos::Max<LO>(max_id));
  if (ids.extent(0) > 0 && (min_id < 0 || max_id >= num_entities)) {
    throw pcms_error(caller + ": hinted " + entity + " ids span [" +
                     std::to_string(min_id) + ", " + std::to_string(max_id) +
                     "], outside [0, " + std::to_string(num_entities) + ")");
  }
}

} // namespace pcms
