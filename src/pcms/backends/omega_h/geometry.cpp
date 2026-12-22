#include "pcms/backends/omega_h/omega_h_geometry.hpp"
#include "pcms/utility/coordinate_system.hpp"
#include "pcms/backends/omega_h/adj_search.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/omega_h_array_utils.hpp"
#include "pcms/utility/detail/profile.hpp"
#include <Omega_h_bbox.hpp>
#include <Omega_h_comm.hpp>
#include "pcms/utility/types.hpp"
#include "pcms/utility/uniform_grid.hpp"
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

namespace pcms
{
using utility::ConvertCoordsTo2D;
using utility::flatten_to_omega_h_reals;
} // namespace pcms

namespace pcms::omega_h
{
// pcms and Omega_h exchange data without conversion
static_assert(std::is_same_v<Real, Omega_h::Real>,
              "pcms and Omega_h real types must match");
static_assert(std::is_same_v<LO, Omega_h::LO>,
              "pcms and Omega_h LO types must match");
static_assert(std::is_same_v<GO, Omega_h::GO>,
              "pcms and Omega_h GO types must match");

} // namespace pcms::omega_h

namespace pcms::detail
{

OmegaHMeshBinding::OmegaHMeshBinding(
  std::shared_ptr<const Geometry> geometry, const BindRequest& request,
  const omega_h::GridPointSearchVariant& search, Omega_h::Mesh& mesh)
  : BoundPoints(std::move(geometry), request), search_(search), mesh_(mesh)
{
  Locate(
    omega_h::detail::ElementGuesses(mesh, request.owners, "OmegaHMeshBinding"));
}

OmegaHMeshBinding::OmegaHMeshBinding(
  std::shared_ptr<const Geometry> geometry, const BindRequest& request,
  const omega_h::GridPointSearchVariant& search, Omega_h::Mesh& mesh,
  Records records)
  : BoundPoints(std::move(geometry), request),
    search_(search),
    mesh_(mesh),
    point_results_(std::move(records)),
    num_records_(NumPoints())
{
  SetFoundFromRecords();
}

void OmegaHMeshBinding::RebindImpl()
{
  Locate({});
}

void OmegaHMeshBinding::SetFoundFromRecords()
{
  std::visit(
    [&](const auto& s) {
      constexpr int Dim = std::decay_t<decltype(s)>::Dimension;
      pcms::detail::ReserveRows(point_found_, "omega_h_point_found",
                                NumPoints());
      const auto found =
        Kokkos::subview(point_found_, std::make_pair(LO{0}, NumPoints()));
      omega_h::detail::FoundFlags<Dim>(Results<Dim>(), found);
      SetFound(found);
    },
    search_);
}

void OmegaHMeshBinding::Locate(Kokkos::View<const LO*, DeviceMemorySpace> hints)
{
  std::visit(
    [&](const auto& s) {
      constexpr int Dim = std::decay_t<decltype(s)>::Dimension;
      using Results = Kokkos::View<typename std::decay_t<decltype(s)>::Result*,
                                   DeviceMemorySpace>;
      const LO n = NumPoints();
      const auto first = std::make_pair(LO{0}, n);
      if (!std::holds_alternative<Results>(point_results_)) {
        point_results_ = Results{};
      }
      auto& results = std::get<Results>(point_results_);
      if (results.extent(0) < static_cast<std::size_t>(n)) {
        num_records_ = 0; // the records do not survive a reallocation
      }
      pcms::detail::ReserveRows(results, "omega_h_point_results", n);
      pcms::detail::ReserveRows(point_guesses_, "omega_h_point_guesses", n);
      const auto point_results = Kokkos::subview(results, first);
      const auto point_guesses = Kokkos::subview(point_guesses_, first);
      Kokkos::View<const LO*, DeviceMemorySpace> guesses;
      if (hints.extent(0) > 0) {
        Kokkos::deep_copy(point_guesses, hints);
        guesses = point_guesses;
      } else if (num_records_ > 0) {
        // the elements of the last records; the search overwrites the records
        omega_h::detail::ElementsOfResults<Dim>(mesh_, point_results,
                                                num_records_, point_guesses);
        guesses = point_guesses;
      }
      s.Locate(LocatedPointValues(), guesses, point_results);
      num_records_ = n;
    },
    search_);
  SetFoundFromRecords();
}

} // namespace pcms::detail

namespace pcms::omega_h
{

namespace detail
{

Kokkos::View<const LO*, DeviceMemorySpace> ElementGuesses(
  Omega_h::Mesh& mesh, const OwnerHints& owners, const std::string& caller)
{
  const int dim = mesh.dim();
  const int entity_dim = owners.entity_dim;
  if (owners.entities.extent(0) == 0 || entity_dim < 0 || entity_dim > dim) {
    return {};
  }
  static const char* const names[] = {"vertex", "edge", "face", "region"};
  pcms::detail::CheckEntityIds(owners.entities, mesh.nents(entity_dim), caller,
                               entity_dim == dim ? "element"
                                                 : names[entity_dim]);
  if (entity_dim == dim) {
    return owners.entities;
  }
  Kokkos::View<LO*, DeviceMemorySpace> guesses(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "omega_h_element_guesses"),
    owners.entities.extent(0));
  if (dim == 2) {
    ElementsOfEntities<2>(mesh, entity_dim, owners.entities, guesses);
  } else {
    ElementsOfEntities<3>(mesh, entity_dim, owners.entities, guesses);
  }
  return guesses;
}

Kokkos::View<bool*, DeviceMemorySpace> OwnedEntityFlags(
  const OmegaHGeometry& geometry, int dim)
{
  auto& mesh = geometry.GetMesh();
  const LO n = mesh.nents(dim);
  const auto mesh_owned = mesh.owned(dim);
  // the mask is per vertex: it applies to vertices only
  const auto mask = geometry.GetOwnedMask();
  const bool masked = dim == 0 && mask.size() > 0;
  PCMS_ALWAYS_ASSERT(!masked || mask.size() == n);
  Kokkos::View<bool*, DeviceMemorySpace> owned("owned", n);
  Kokkos::parallel_for(
    "pcms::OwnedEntityFlags",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, n),
    KOKKOS_LAMBDA(LO i) {
      owned(i) = mesh_owned[i] != 0 && (!masked || mask[i] != 0);
    });
  return owned;
}

Kokkos::View<LO*, DeviceMemorySpace> OwnedEntities(
  const OmegaHGeometry& geometry, int dim)
{
  const auto owned = OwnedEntityFlags(geometry, dim);
  const LO n = static_cast<LO>(owned.extent(0));
  LO num_owned = 0;
  Kokkos::parallel_reduce(
    "pcms::CountOwnedEntities",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, n),
    KOKKOS_LAMBDA(LO i, LO & count) { count += owned(i) ? 1 : 0; }, num_owned);
  Kokkos::View<LO*, DeviceMemorySpace> entities("owned_entities", num_owned);
  Kokkos::parallel_scan(
    "pcms::OwnedEntities",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, n),
    KOKKOS_LAMBDA(LO i, LO & next, bool final) {
      if (owned(i)) {
        if (final) {
          entities(next) = i;
        }
        ++next;
      }
    });
  return entities;
}

} // namespace detail

GridPointSearchVariant MakeGridSearch(Omega_h::Mesh& mesh,
                                      const SearchOptions& options)
{
  if (mesh.dim() == 2) {
    const LO n = options.divisions > 0
                   ? options.divisions
                   : pcms::detail::DivisionsPerAxisForMesh<2>(mesh.nelems());
    return CreateGridPointSearch(mesh, {n, n}, options.tolerance);
  }
  if (mesh.dim() == 3) {
    const LO n = options.divisions > 0
                   ? options.divisions
                   : pcms::detail::DivisionsPerAxisForMesh<3>(mesh.nelems());
    return CreateGridPointSearch(mesh, {n, n, n}, options.tolerance);
  }
  throw std::invalid_argument(
    "MakeGridSearch: only 2D and 3D meshes are supported");
}

namespace
{

// the localization over the ranks by the box of each rank's vertices, grown
// by the search tolerance
template <int Dim>
std::unique_ptr<localization::DistributedLocalization> RankBoxes(
  Omega_h::Mesh& mesh, const SearchOptions& options)
{
  std::optional<AABBox<Dim>> box;
  if (mesh.nverts() > 0) {
    const auto bounds = Omega_h::find_bounding_box<Dim>(mesh.coords());
    box.emplace();
    for (int d = 0; d < Dim; ++d) {
      box->center[d] = 0.5 * (bounds.min[d] + bounds.max[d]);
      box->half_width[d] =
        0.5 * (bounds.max[d] - bounds.min[d]) + options.tolerance;
    }
  }
  return std::make_unique<localization::DistributedLocalization>(
    std::make_shared<const localization::BoxRankMap<Dim>>(
      mesh.comm()->get_impl(), box));
}

// rows `rows` of `coords` and `results` into `points` and `selected` from row
// `offset` on
template <typename Result>
void SelectRows(Kokkos::View<const LO*, DeviceMemorySpace> rows,
                Rank2View<const Real, DeviceMemorySpace> coords,
                Kokkos::View<const Result*, DeviceMemorySpace> results,
                size_t offset, Kokkos::View<Real**, DeviceMemorySpace> points,
                Kokkos::View<Result*, DeviceMemorySpace> selected)
{
  Kokkos::parallel_for(
    "OmegaHGeometry::SelectRecords",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, rows.extent(0)),
    KOKKOS_LAMBDA(size_t i) { selected(offset + i) = results(rows(i)); });
  Kokkos::parallel_for(
    "OmegaHGeometry::SelectPoints",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0}, {rows.extent(0), points.extent(1)}),
    KOKKOS_LAMBDA(size_t i, size_t d) {
      points(offset + i, d) = coords(rows(i), d);
    });
}

} // namespace

OmegaHGeometry::OmegaHGeometry(Omega_h::Mesh& mesh,
                               std::shared_ptr<const CoordinateSystem> system,
                               OmegaHGeometryOptions options)
  : mesh_(mesh),
    global_id_name_(std::move(options.global_id_name)),
    owned_mask_(std::move(options.owned_mask)),
    system_(
      pcms::detail::ResolveCoordinateSystem(std::move(system), mesh.dim())),
    search_options_(options.search)
{
  if (owned_mask_.size() != 0 && owned_mask_.size() != mesh_.nverts()) {
    throw pcms_error("OmegaHGeometry: the owned mask must have one entry per "
                     "mesh vertex");
  }
  if (!system_->PeriodicAxes().empty()) {
    const auto start = [&]<int Dim>() {
      const auto lower = Omega_h::find_bounding_box<Dim>(mesh_.coords()).min;
      for (int d = 0; d < Dim; ++d) {
        domain_start_[d] = mesh_.comm()->allreduce(lower[d], OMEGA_H_MIN);
      }
    };
    if (mesh_.dim() == 2) {
      start.template operator()<2>();
    } else {
      start.template operator()<3>();
    }
  }
  if (mesh_.comm()->size() > 1) {
    distributed_ = mesh_.dim() == 2 ? RankBoxes<2>(mesh_, search_options_)
                                    : RankBoxes<3>(mesh_, search_options_);
  }
}

namespace
{
Omega_h::Mesh& RequireOwnedMesh(
  const std::shared_ptr<Omega_h::Mesh>& mesh,
  const std::shared_ptr<Omega_h::Library>& library)
{
  if (!mesh || !library || mesh->library() != library.get()) {
    throw pcms_error("OmegaHGeometry: expected a mesh and its library");
  }
  return *mesh;
}
} // namespace

OmegaHGeometry::OmegaHGeometry(std::shared_ptr<Omega_h::Mesh> mesh,
                               std::shared_ptr<Omega_h::Library> library,
                               std::shared_ptr<const CoordinateSystem> system,
                               OmegaHGeometryOptions options)
  : OmegaHGeometry(RequireOwnedMesh(mesh, library), std::move(system),
                   std::move(options))
{
  library_owner_ = std::move(library);
  mesh_owner_ = std::move(mesh);
}

const GridPointSearchVariant& OmegaHGeometry::Search() const
{
  std::call_once(search_once_, [this] {
    search_ = std::make_unique<GridPointSearchVariant>(
      MakeGridSearch(mesh_, search_options_));
  });
  return *search_;
}

std::shared_ptr<BoundPoints> OmegaHGeometry::BindImpl(
  const BindRequest& request) const
{
  PCMS_FUNCTION_TIMER;
  if (distributed_ == nullptr || request.owners.geometry.get() == this) {
    return std::make_shared<pcms::detail::OmegaHMeshBinding>(
      shared_from_this(), request, Search(), mesh_);
  }
  return std::make_shared<localization::DistributedBinding>(
    shared_from_this(), request, *distributed_, here_);
}

std::shared_ptr<BoundPoints> OmegaHGeometry::Here::Bind(
  CoordinateView<DeviceMemorySpace> points) const
{
  return std::make_shared<pcms::detail::OmegaHMeshBinding>(
    geometry_.shared_from_this(),
    BindRequest{std::move(points), OutOfBoundsPolicy{OutOfBoundsMode::FILL}},
    geometry_.Search(), geometry_.mesh_);
}

std::shared_ptr<BoundPoints> OmegaHGeometry::Here::Select(
  std::span<const Rows> parts) const
{
  using pcms::detail::OmegaHMeshBinding;
  size_t total = 0;
  for (const auto& part : parts) {
    total += part.rows.extent(0);
  }
  const int dim = geometry_.mesh_.dim();
  Kokkos::View<Real**, DeviceMemorySpace> points("selected_points", total, dim);
  OmegaHMeshBinding::Records records;
  std::visit(
    [&](const auto& search) {
      constexpr int Dim = std::decay_t<decltype(search)>::Dimension;
      using Result = typename std::decay_t<decltype(search)>::Result;
      Kokkos::View<Result*, DeviceMemorySpace> selected("selected_records",
                                                        total);
      size_t offset = 0;
      for (const auto& part : parts) {
        const auto& from = dynamic_cast<const OmegaHMeshBinding&>(*part.bind);
        SelectRows<Result>(part.rows, from.LocatedPoints().GetValues(),
                           from.Results<Dim>(), offset, points, selected);
        offset += part.rows.extent(0);
      }
      records = selected;
    },
    geometry_.Search());
  return std::make_shared<OmegaHMeshBinding>(
    geometry_.shared_from_this(),
    BindRequest{CoordinateView<DeviceMemorySpace>(geometry_.system_,
                                                  MakeConstRank2View(points)),
                OutOfBoundsPolicy{OutOfBoundsMode::FILL}},
    geometry_.Search(), geometry_.mesh_, std::move(records));
}

Kokkos::View<const LO*, DeviceMemorySpace> OmegaHGeometry::FindElementSeeds(
  Kokkos::View<const Real**, DeviceMemorySpace> points,
  Kokkos::View<const LO*, DeviceMemorySpace> guesses) const
{
  if (points.extent(1) != static_cast<std::size_t>(mesh_.dim())) {
    throw pcms_error("OmegaHGeometry::FindElementSeeds: point dimension "
                     "differs from the mesh dimension");
  }
  return std::visit(
    [&](const auto& s) -> Kokkos::View<const LO*, DeviceMemorySpace> {
      constexpr int Dim = std::decay_t<decltype(s)>::Dimension;
      Kokkos::View<typename std::decay_t<decltype(s)>::Result*,
                   DeviceMemorySpace>
        results(Kokkos::view_alloc(Kokkos::WithoutInitializing,
                                   "point search result"),
                points.extent(0));
      s.Locate(points, guesses, results);
      return detail::LiftElements<Dim>(
        mesh_, Kokkos::View<const typename std::decay_t<decltype(s)>::Result*,
                            DeviceMemorySpace>(results));
    },
    Search());
}

namespace
{

// Per entity of `dim`, its index among the owned entities, or -1 for a ghost;
// empty when every entity is owned, where the two numberings are the same.
Kokkos::View<const LO*, DeviceMemorySpace> OwnedSiteNumbering(
  const OmegaHGeometry& geometry, int dim)
{
  const auto owned = detail::OwnedEntityFlags(geometry, dim);
  const LO n = static_cast<LO>(owned.extent(0));
  Kokkos::View<LO*, DeviceMemorySpace> numbering(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "owned_site_numbering"), n);
  LO num_owned = 0;
  Kokkos::parallel_scan(
    "pcms::OwnedSiteNumbering",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, n),
    KOKKOS_LAMBDA(LO i, LO & next, bool final) {
      if (final) {
        numbering(i) = owned(i) ? next : -1;
      }
      next += owned(i) ? 1 : 0;
    },
    num_owned);
  if (num_owned == n) {
    return {};
  }
  return numbering;
}

} // namespace

SupportResults OmegaHGeometry::Neighbourhood(
  CoordinateView<DeviceMemorySpace> coords, int site_dim,
  const NeighbourhoodOptions& options, const OwnerHints& owners) const
{
  pcms::detail::CheckNeighbourhoodArguments(*this, coords, options,
                                            "OmegaHGeometry::Neighbourhood");
  // the search measures Euclidean distances
  if (!GetCoordinateSystem()->IsOrthonormal()) {
    throw pcms_error("OmegaHGeometry::Neighbourhood: requires a coordinate "
                     "system whose metric is the identity; got '" +
                     std::string(GetCoordinateSystem()->Kind()) + "'");
  }
  if (site_dim != 0 && site_dim != mesh_.dim()) {
    throw pcms_error("OmegaHGeometry::Neighbourhood: the sites must be the "
                     "mesh vertices (site_dim 0) or the element centroids "
                     "(site_dim " +
                     std::to_string(mesh_.dim()) + "), got " +
                     std::to_string(site_dim));
  }
  const auto flat_points = flatten_to_omega_h_reals(coords.GetValues());
  const LO n = static_cast<LO>(coords.GetValues().extent(0));
  const int dim = mesh_.dim();
  // the element Bind's search finds for each point, starting from the hint
  // (for a point outside the mesh, the element nearest it; -1, and so no
  // supports, if its grid cell has none)
  const auto points = ConvertCoordsTo2D(flat_points, n, dim);
  const auto seeds = FindElementSeeds(
    points, detail::ElementGuesses(
              mesh_, owners.Names(*this, n) ? owners : OwnerHints{},
              "OmegaHGeometry::Neighbourhood"));
  return searchNeighbors(mesh_, site_dim, flat_points, dim, seeds,
                         options.radius * options.radius, options.min_supports,
                         3 * options.min_supports, options.adapt_radius,
                         OwnedSiteNumbering(*this, site_dim));
}

Real OmegaHGeometry::DomainStart(int axis) const
{
  return domain_start_[axis];
}

void OmegaHGeometry::SumOverRanks(std::span<Real> values) const
{
  for (auto& value : values) {
    value = mesh_.comm()->allreduce(value, OMEGA_H_SUM);
  }
}

void OmegaHGeometry::MaxOverRanks(std::span<Real> values) const
{
  for (auto& value : values) {
    value = mesh_.comm()->allreduce(value, OMEGA_H_MAX);
  }
}

} // namespace pcms::omega_h
