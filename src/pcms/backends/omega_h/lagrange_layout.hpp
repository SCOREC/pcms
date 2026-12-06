#ifndef PCMS_BACKENDS_OMEGA_H_LAGRANGE_LAYOUT_HPP
#define PCMS_BACKENDS_OMEGA_H_LAGRANGE_LAYOUT_HPP

#include <Omega_h_mesh.hpp>
#include <memory>
#include "pcms/utility/arrays.hpp"
#include "pcms/backends/omega_h/omega_h_geometry.hpp"
#include "pcms/field/field_layout.hpp"
#include "pcms/field/field.hpp"

namespace pcms::omega_h
{

// Layout for native Omega_h Lagrange fields.
//   order 0: one DOF holder per element (centroid coordinates)
//   order 1: one DOF holder per vertex (barycentric interpolation)
// Throws std::invalid_argument for any other order.
class OmegaHLagrangeLayout : public FieldLayout
{
public:
  /// The layout is on `geometry`, whose mesh it lays out, and takes its
  /// coordinate system, its global id tag name and its owned mask. The mask is
  /// per vertex: it applies to the DOF holders of an order-1 layout and not to
  /// those of an order-0 layout.
  /// @throws pcms_error if `geometry` is null
  /// @param name the layout's name (FieldLayout::GetName)
  /// @throws std::invalid_argument if `order` is neither 0 nor 1
  OmegaHLagrangeLayout(std::shared_ptr<const OmegaHGeometry> geometry,
                       int order, int num_components, std::string name = "");

  int GetNumComponents() const override;
  LO GetNumDofHolder() const override;
  GO GetNumGlobalDofHolder() const override;

  GlobalIDView<HostMemorySpace> GetGidsHost() const override;
  /// @return the global ids of the DOF holders with ghosts, in mesh order
  [[nodiscard]] GlobalIDView<DeviceMemorySpace> GetGidsWithGhosts() const;
  CoordinateView<DeviceMemorySpace> GetDOFHolderCoordinates() const override;
  EntOffsetsArray GetEntOffsets() const override;

  [[nodiscard]] bool IsDistributed() const override;

  int GetDimension() const override;
  int GetDOFHolderEntityDim() const override;

  Rank1View<const LO, HostMemorySpace>
  GetDOFHolderClassificationDimensionsHost() const override;
  Rank1View<const LO, HostMemorySpace> GetDOFHolderClassificationIdsHost()
    const override;

  int GetOrder() const;
  Omega_h::Mesh& GetMesh() const;

  // Maps each local DOF holder, ghosts included, to its contiguous active
  // index, ordered by GID within each entity block. Components are not
  // included in the permutation. For local GIDs [102, 7, 41, 19], the
  // permutation is [3, 0, 2, 1]. Thus holder i, component c is read from
  // values(permutation(i), c), or from
  // flat_values[permutation(i) * num_components + c].
  Kokkos::View<const LO*, HostMemorySpace> GetGlobalToLocalPermutationHost()
    const;
  Kokkos::View<const LO*, DeviceMemorySpace> GetGlobalToLocalPermutation()
    const;

private:
  Omega_h::Mesh& mesh_;
  int order_;
  int num_components_;
  // number of DOF holders, owned and ghost
  LO num_with_ghosts_ = 0;

  Omega_h::Write<Omega_h::GO> gids_;
  Kokkos::View<Real**, DeviceMemorySpace> coords_2d_;
  Omega_h::Read<Real> coords_; // device coordinates
  Kokkos::View<bool*, DeviceMemorySpace> owned_;
  Omega_h::Read<Omega_h::ClassId> class_ids_;
  Omega_h::Read<Omega_h::I8> class_dims_;
  LO num_owned_ = 0;
  Kokkos::View<GO*, HostMemorySpace> owned_gids_host_;
  Kokkos::View<Real**, DeviceMemorySpace> owned_coords_2d_;
  Kokkos::View<LO*, HostMemorySpace> owned_indices_host_;
  Kokkos::View<LO*, DeviceMemorySpace> owned_indices_;

  Kokkos::View<LO*, HostMemorySpace> owned_classification_dims_host_;
  Kokkos::View<LO*, HostMemorySpace> owned_classification_ids_host_;

  // built in the constructor, so that first access does not race
  Kokkos::View<LO*, HostMemorySpace> global_to_local_host_;
  Kokkos::View<LO*, DeviceMemorySpace> global_to_local_;

  // Entity offsets over the DOF holders with ghosts.
  EntOffsetsArray EntOffsetsWithGhosts() const;
  void BuildOwnedViews();
  // Requires the owned views and the classification arrays.
  void BuildOwnedClassification();
  // Requires the GIDs.
  void BuildGlobalToLocalPermutation();
};

} // namespace pcms::omega_h
#endif // PCMS_BACKENDS_OMEGA_H_LAGRANGE_LAYOUT_HPP
