#include "pcms/backends/omega_h/lagrange_layout.hpp"
#include "pcms/field/gid_permutation.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/mesh_geometry.hpp"
#include "pcms/utility/omega_h_array_utils.hpp"
#include "pcms/utility/detail/profile.hpp"
#include <stdexcept>

namespace pcms
{
using utility::ConvertCoordsTo2D;
using utility::EnsureClassification;
using utility::get_entity_centroids;
} // namespace pcms

namespace pcms::omega_h
{

namespace
{
int EntityDimForOrder(int order, int mesh_dim)
{
  switch (order) {
    case 0: return mesh_dim; // one DOF per element
    case 1: return 0;        // one DOF per vertex
    default:
      throw std::invalid_argument(
        "OmegaHLagrangeLayout: only order 0 and 1 are supported");
  }
}

template <typename T>
Omega_h::Write<Omega_h::GO> GetGidsHelper(Omega_h::Mesh& mesh, int entity_dim,
                                          const std::string& global_id_name)
{
  auto dim_gids = mesh.get_array<T>(entity_dim, global_id_name);
  Omega_h::Write<Omega_h::GO> gids(dim_gids.size());
  Omega_h::parallel_for(
    dim_gids.size(), OMEGA_H_LAMBDA(int i) { gids[i] = dim_gids[i]; });
  return gids;
}

Omega_h::Write<Omega_h::GO> BuildGids(Omega_h::Mesh& mesh, int entity_dim,
                                      const std::string& global_id_name)
{
  auto tag = mesh.get_tagbase(entity_dim, global_id_name);
  Omega_h::Write<Omega_h::GO> gids;
  if (Omega_h::is<Omega_h::GO>(tag)) {
    gids = GetGidsHelper<Omega_h::GO>(mesh, entity_dim, global_id_name);
  } else if (Omega_h::is<Omega_h::LO>(tag)) {
    gids = GetGidsHelper<Omega_h::LO>(mesh, entity_dim, global_id_name);
  } else {
    std::cerr << "Weird tag type for global arrays.\n";
    std::abort();
  }
  return gids;
}

Omega_h::Mesh& MeshOf(const std::shared_ptr<const OmegaHGeometry>& geometry)
{
  if (geometry == nullptr) {
    throw pcms_error("OmegaHLagrangeLayout: the geometry must not be null");
  }
  return geometry->GetMesh();
}

} // namespace

OmegaHLagrangeLayout::OmegaHLagrangeLayout(
  std::shared_ptr<const OmegaHGeometry> geometry, int order, int num_components,
  std::string name)
  : FieldLayout(std::move(name)),
    mesh_(MeshOf(geometry)),
    order_(order),
    num_components_(num_components)
{
  PCMS_FUNCTION_TIMER;
  SetCoordinateSystem(geometry->GetCoordinateSystem());
  int entity_dim = EntityDimForOrder(order_, mesh_.dim());
  num_with_ghosts_ = mesh_.nents(entity_dim);

  EnsureClassification(mesh_);
  gids_ = BuildGids(mesh_, entity_dim, geometry->GetGlobalIdName());
  coords_ = get_entity_centroids(mesh_, entity_dim);
  coords_2d_ = ConvertCoordsTo2D(coords_, mesh_.nents(entity_dim), mesh_.dim());
  owned_ = detail::OwnedEntityFlags(*geometry, entity_dim);
  BuildOwnedViews();

  class_ids_ = Omega_h::Read<Omega_h::ClassId>(
    mesh_.get_array<Omega_h::ClassId>(entity_dim, "class_id"));
  class_dims_ = Omega_h::Read<Omega_h::I8>(
    mesh_.get_array<Omega_h::I8>(entity_dim, "class_dim"));

  BuildOwnedClassification();

  BuildGlobalToLocalPermutation();
  SetGeometry(std::move(geometry));
}

int OmegaHLagrangeLayout::GetNumComponents() const
{
  return num_components_;
}

LO OmegaHLagrangeLayout::GetNumDofHolder() const
{
  return num_owned_;
}

GO OmegaHLagrangeLayout::GetNumGlobalDofHolder() const
{
  return mesh_.nglobal_ents(EntityDimForOrder(order_, mesh_.dim()));
}

GlobalIDView<HostMemorySpace> OmegaHLagrangeLayout::GetGidsHost() const
{
  return GlobalIDView<HostMemorySpace>(owned_gids_host_.data(),
                                       owned_gids_host_.size());
}

GlobalIDView<DeviceMemorySpace> OmegaHLagrangeLayout::GetGidsWithGhosts() const
{
  return GlobalIDView<DeviceMemorySpace>(gids_.data(), gids_.size());
}

CoordinateView<DeviceMemorySpace>
OmegaHLagrangeLayout::GetDOFHolderCoordinates() const
{
  using LayoutPolicy =
    pcms::detail::default_layout_for_memory_space_t<DeviceMemorySpace>;
  Rank2View<const Real, DeviceMemorySpace, LayoutPolicy> coords_view(
    owned_coords_2d_.data(), num_owned_, mesh_.dim());
  return CoordinateView<DeviceMemorySpace, LayoutPolicy>{GetCoordinateSystem(),
                                                         coords_view};
}

void OmegaHLagrangeLayout::BuildOwnedViews()
{
  auto owned = pcms::detail::BuildOwnedLayoutData(
    owned_,
    Kokkos::View<const GO*, DeviceMemorySpace>(gids_.data(), gids_.size()),
    coords_2d_, mesh_.dim());
  num_owned_ = owned.num_owned;
  owned_indices_host_ = owned.owned_indices_host;
  owned_gids_host_ = owned.owned_gids_host;
  owned_coords_2d_ = owned.owned_coords_2d;
  owned_indices_ = owned.owned_indices;
}

bool OmegaHLagrangeLayout::IsDistributed() const
{
  return mesh_.comm()->size() > 1;
}

EntOffsetsArray OmegaHLagrangeLayout::GetEntOffsets() const
{
  return num_owned_ == num_with_ghosts_
           ? EntOffsetsWithGhosts()
           : pcms::detail::OwnedEntOffsets(EntOffsetsWithGhosts(),
                                           owned_indices_host_);
}

EntOffsetsArray OmegaHLagrangeLayout::EntOffsetsWithGhosts() const
{
  // Slot i holds the starting DOF index for entity dimension i.
  // Slot 4 holds the total DOF count.
  // For order-1 (entity_dim=0): offsets = {0, n, n, n, n}
  // For order-0 (entity_dim=mesh.dim()): offsets = {0,..,0, n, n}
  EntOffsetsArray offsets{};
  offsets.fill(0);
  int entity_dim = EntityDimForOrder(order_, mesh_.dim());
  LO n = mesh_.nents(entity_dim);
  for (int i = entity_dim + 1; i < ent_offsets_len; ++i)
    offsets[i] = n;
  return offsets;
}

int OmegaHLagrangeLayout::GetDimension() const
{
  return mesh_.dim();
}

int OmegaHLagrangeLayout::GetDOFHolderEntityDim() const
{
  return EntityDimForOrder(order_, mesh_.dim());
}

Rank1View<const LO, HostMemorySpace>
OmegaHLagrangeLayout::GetDOFHolderClassificationDimensionsHost() const
{
  return pcms::detail::make_const_array_view(owned_classification_dims_host_);
}

Rank1View<const LO, HostMemorySpace>
OmegaHLagrangeLayout::GetDOFHolderClassificationIdsHost() const
{
  return pcms::detail::make_const_array_view(owned_classification_ids_host_);
}

void OmegaHLagrangeLayout::BuildOwnedClassification()
{
  pcms::detail::BuildOwnedClassificationHost(
    class_dims_, class_ids_, owned_indices_, owned_classification_dims_host_,
    owned_classification_ids_host_);
}

int OmegaHLagrangeLayout::GetOrder() const
{
  return order_;
}

Omega_h::Mesh& OmegaHLagrangeLayout::GetMesh() const
{
  return mesh_;
}

void OmegaHLagrangeLayout::BuildGlobalToLocalPermutation()
{
  // The sort runs on the host; the GIDs are copied there only for it.
  const auto gids_host = Kokkos::create_mirror_view_and_copy(
    HostMemorySpace(),
    Kokkos::View<const GO*, DeviceMemorySpace>(gids_.data(), gids_.size()));
  const auto permutation = field::BuildSortedGidPermutation(
    GlobalIDView<HostMemorySpace>(gids_host.data(), gids_host.size()),
    EntOffsetsWithGhosts());
  global_to_local_host_ = Kokkos::View<LO*, HostMemorySpace>(
    "global_to_local_host", permutation.size());
  for (size_t i = 0; i < permutation.size(); ++i)
    global_to_local_host_(i) = permutation[i];

  global_to_local_ =
    Kokkos::View<LO*, DeviceMemorySpace>("global_to_local", permutation.size());
  Kokkos::deep_copy(global_to_local_, global_to_local_host_);
}

Kokkos::View<const LO*, HostMemorySpace>
OmegaHLagrangeLayout::GetGlobalToLocalPermutationHost() const
{
  return global_to_local_host_;
}

Kokkos::View<const LO*, DeviceMemorySpace>
OmegaHLagrangeLayout::GetGlobalToLocalPermutation() const
{
  return global_to_local_;
}

} // namespace pcms::omega_h
