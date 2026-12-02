#include "pcms/backends/mfem/layout.hpp"

#include "pcms/utility/arrays.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/profile.hpp"

#include <memory>
#include <vector>

namespace pcms::mfem
{

MFEMLayout::MFEMLayout(
  ::mfem::ParMesh& pmesh, ::mfem::ParFiniteElementSpace& pfes,
  std::shared_ptr<const CoordinateSystem> coordinate_system, std::string name)
  : FieldLayout(std::move(name)),
    pmesh_(pmesh),
    pfes_(pfes),
    dim_(pmesh.SpaceDimension())
{
  PCMS_FUNCTION_TIMER;
  SetCoordinateSystem(
    pcms::detail::ResolveCoordinateSystem(std::move(coordinate_system), dim_));

  AssertVertexScalarSpace();

  // The DOF holders are the owned vertices in local vertex order; a shared
  // vertex another rank owns has no true DOF here.
  const int nv = pmesh_.GetNV();
  std::vector<LO> owned_vertices;
  ::mfem::Array<int> vdofs;
  for (int v = 0; v < nv; ++v) {
    pfes_.GetVertexDofs(v, vdofs);
    PCMS_ALWAYS_ASSERT(vdofs.Size() == 1);
    if (pfes_.GetLocalTDofNumber(vdofs[0]) >= 0) {
      owned_vertices.push_back(v);
    }
  }
  num_owned_ = static_cast<LO>(owned_vertices.size());
  PCMS_ALWAYS_ASSERT(num_owned_ == static_cast<LO>(pfes_.GetTrueVSize()));
  owned_vertices_host_ =
    Kokkos::View<LO*, HostMemorySpace>("mfem_owned_vertices", num_owned_);
  for (LO o = 0; o < num_owned_; ++o) {
    owned_vertices_host_(o) = owned_vertices[static_cast<size_t>(o)];
  }

  ::mfem::Array<HYPRE_BigInt> vertex_gids;
  pmesh_.GetGlobalVertexIndices(vertex_gids);
  Kokkos::View<Real**, HostMemorySpace> coords_host("mfem_coords_host",
                                                    num_owned_, dim_);
  gids_host_ = Kokkos::View<GO*, HostMemorySpace>("mfem_gids", num_owned_);
  owned_host_ = Kokkos::View<bool*, HostMemorySpace>("mfem_owned", num_owned_);
  Kokkos::deep_copy(owned_host_, true);
  classification_dims_host_ =
    Kokkos::View<LO*, HostMemorySpace>("mfem_class_dims", num_owned_);
  classification_ids_host_ =
    Kokkos::View<LO*, HostMemorySpace>("mfem_class_ids", num_owned_);
  for (LO o = 0; o < num_owned_; ++o) {
    const LO v = owned_vertices_host_(o);
    const double* x = pmesh_.GetVertex(v);
    for (int d = 0; d < dim_; ++d) {
      coords_host(o, d) = static_cast<Real>(x[d]);
    }
    gids_host_(o) = static_cast<GO>(vertex_gids[v]);
    classification_dims_host_(o) = 0;
    classification_ids_host_(o) = v;
  }
  coords_ =
    Kokkos::View<Real**, DeviceMemorySpace>("mfem_coords", num_owned_, dim_);
  pcms::detail::CopyHostRank2ViewToDeviceView(coords_,
                                              MakeConstRank2View(coords_host));
}

void MFEMLayout::AssertVertexScalarSpace() const
{
  PCMS_ALWAYS_ASSERT(pfes_.GetVDim() == 1);
  PCMS_ALWAYS_ASSERT(pfes_.GetNDofs() == pmesh_.GetNV());
}

int MFEMLayout::GetNumComponents() const
{
  return 1;
}

LO MFEMLayout::GetNumDofHolder() const
{
  return num_owned_;
}

GO MFEMLayout::GetNumGlobalDofHolder() const
{
  return static_cast<GO>(pfes_.GlobalTrueVSize());
}

Rank1View<const bool, HostMemorySpace> MFEMLayout::GetOwnedHost() const
{
  return pcms::detail::make_const_array_view(owned_host_);
}

GlobalIDView<HostMemorySpace> MFEMLayout::GetGidsHost() const
{
  return GlobalIDView<HostMemorySpace>(gids_host_.data(), gids_host_.size());
}

CoordinateView<DeviceMemorySpace> MFEMLayout::GetDOFHolderCoordinates() const
{
  return CoordinateView<DeviceMemorySpace>{GetCoordinateSystem(),
                                           MakeConstRank2View(coords_)};
}

bool MFEMLayout::IsDistributed() const
{
  return true;
}

EntOffsetsArray MFEMLayout::GetEntOffsets() const
{
  EntOffsetsArray offsets{};
  offsets.fill(0);
  const auto n = static_cast<size_t>(GetNumDofHolder());
  for (int i = 1; i < ent_offsets_len; ++i) {
    offsets[i] = n;
  }
  return offsets;
}

int MFEMLayout::GetDimension() const
{
  return dim_;
}

Rank1View<const LO, HostMemorySpace>
MFEMLayout::GetDOFHolderClassificationDimensionsHost() const
{
  return pcms::detail::make_const_array_view(classification_dims_host_);
}

Rank1View<const LO, HostMemorySpace>
MFEMLayout::GetDOFHolderClassificationIdsHost() const
{
  return pcms::detail::make_const_array_view(classification_ids_host_);
}

Kokkos::View<bool*, HostMemorySpace> MFEMLayout::OverlapMaskFromAttribute(
  ::mfem::ParMesh& pmesh, int attribute)
{
  PCMS_FUNCTION_TIMER;

  const int nv = pmesh.GetNV();
  std::vector<bool> in_attribute(static_cast<size_t>(nv), false);
  ::mfem::Array<int> verts;
  for (int e = 0; e < pmesh.GetNE(); ++e) {
    if (pmesh.GetAttribute(e) != attribute) {
      continue;
    }
    pmesh.GetElementVertices(e, verts);
    for (int j = 0; j < verts.Size(); ++j) {
      in_attribute[static_cast<size_t>(verts[j])] = true;
    }
  }

  // A shared vertex is owned by its group's master, the rule the H1 space
  // uses for its true DOFs.
  std::vector<bool> owned(static_cast<size_t>(nv), true);
  for (int g = 1; g < pmesh.GetNGroups(); ++g) {
    if (pmesh.gtopo.IAmMaster(g)) {
      continue;
    }
    for (int i = 0; i < pmesh.GroupNVertices(g); ++i) {
      owned[static_cast<size_t>(pmesh.GroupVertex(g, i))] = false;
    }
  }

  std::vector<bool> overlap;
  for (int v = 0; v < nv; ++v) {
    if (owned[static_cast<size_t>(v)]) {
      overlap.push_back(in_attribute[static_cast<size_t>(v)]);
    }
  }
  Kokkos::View<bool*, HostMemorySpace> mask("mfem_overlap_mask",
                                            overlap.size());
  for (size_t o = 0; o < overlap.size(); ++o) {
    mask(o) = overlap[o];
  }
  return mask;
}

} // namespace pcms::mfem
