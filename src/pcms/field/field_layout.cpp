#include "pcms/field/field_layout.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/assert.hpp"

namespace pcms
{

OwnerHints DOFHolderOwners(const FieldLayout& layout)
{
  const int entity_dim = layout.GetDOFHolderEntityDim();
  if (layout.GetGeometry() == nullptr || entity_dim < 0) {
    return {};
  }
  // DOF holder i is taken to be the i-th entity of the layout's one populated
  // dimension, whose block starts at that dimension's offset; with ghosts it is
  // only a guess
  const LO n = layout.GetNumDofHolder();
  const auto first = static_cast<LO>(layout.GetEntOffsets()[entity_dim]);
  Kokkos::View<LO*, DeviceMemorySpace> entities(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "dof_holder_owners"), n);
  Kokkos::parallel_for(
    "DOFHolderOwners",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, n),
    KOKKOS_LAMBDA(const LO i) { entities(i) = i - first; });
  return OwnerHints{layout.GetGeometry(), entity_dim, entities};
}

GlobalIDView<DeviceMemorySpace> FieldLayout::GetGids() const
{
  const auto host = GetGidsHost();
  if (gids_.extent(0) != host.size()) {
    Kokkos::View<GO*, HostMemorySpace> copy("field_layout_gids", host.size());
    for (std::size_t i = 0; i < host.size(); ++i) {
      copy(i) = host[i];
    }
    gids_ = Kokkos::create_mirror_view_and_copy(DeviceMemorySpace{}, copy);
  }
  return GlobalIDView<DeviceMemorySpace>(gids_.data(), gids_.size());
}

} // namespace pcms
