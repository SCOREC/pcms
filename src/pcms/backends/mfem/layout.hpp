#ifndef PCMS_BACKENDS_MFEM_LAYOUT_HPP
#define PCMS_BACKENDS_MFEM_LAYOUT_HPP

#include "pcms/utility/coordinate_system.hpp"
#include "pcms/field/field_layout.hpp"

#include <mfem.hpp>

#include <memory>

namespace pcms::mfem
{

// Field layout for an MFEM order-1 H1 (vertex) scalar field. The DOF holders
// are the vertices this rank owns, in local vertex order. Shared vertices
// another rank owns are not listed.
class MFEMLayout : public FieldLayout
{
public:
  MFEMLayout(::mfem::ParMesh& pmesh, ::mfem::ParFiniteElementSpace& pfes,
             std::shared_ptr<const CoordinateSystem> coordinate_system,
             std::string name = "");

  int GetNumComponents() const override;
  LO GetNumDofHolder() const override;
  GO GetNumGlobalDofHolder() const override;

  Rank1View<const bool, HostMemorySpace> GetOwnedHost() const override;
  GlobalIDView<HostMemorySpace> GetGidsHost() const override;
  CoordinateView<DeviceMemorySpace> GetDOFHolderCoordinates() const override;

  [[nodiscard]] bool IsDistributed() const override;
  EntOffsetsArray GetEntOffsets() const override;
  int GetDimension() const override;

  Rank1View<const LO, HostMemorySpace>
  GetDOFHolderClassificationDimensionsHost() const override;

  Rank1View<const LO, HostMemorySpace> GetDOFHolderClassificationIdsHost()
    const override;

  ::mfem::ParMesh& GetMesh() const noexcept { return pmesh_; }
  ::mfem::ParFiniteElementSpace& GetFESpace() const noexcept { return pfes_; }

  // Overlap mask over the DOF holders of a layout on pmesh (the owned
  // vertices, in local vertex order): true where the vertex belongs to an
  // element with the given attribute.
  static Kokkos::View<bool*, HostMemorySpace> OverlapMaskFromAttribute(
    ::mfem::ParMesh& pmesh, int attribute);

private:
  void AssertVertexScalarSpace() const;

  ::mfem::ParMesh& pmesh_;
  ::mfem::ParFiniteElementSpace& pfes_;
  int dim_;
  LO num_owned_;
  // The local vertex of each DOF holder.
  Kokkos::View<LO*, HostMemorySpace> owned_vertices_host_;

  Kokkos::View<Real**, DeviceMemorySpace> coords_;
  Kokkos::View<bool*, HostMemorySpace> owned_host_;
  Kokkos::View<GO*, HostMemorySpace> gids_host_;
  Kokkos::View<LO*, HostMemorySpace> classification_dims_host_;
  Kokkos::View<LO*, HostMemorySpace> classification_ids_host_;
};

} // namespace pcms::mfem

#endif // PCMS_BACKENDS_MFEM_LAYOUT_HPP
