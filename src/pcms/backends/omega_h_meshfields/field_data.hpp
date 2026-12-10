#ifndef PCMS_BACKENDS_OMEGA_H_MESHFIELDS_FIELD_DATA_HPP
#define PCMS_BACKENDS_OMEGA_H_MESHFIELDS_FIELD_DATA_HPP

#include "pcms/backends/omega_h_meshfields/layout.hpp"
#include "pcms/backends/omega_h_meshfields/evaluator_backend.hpp"
#include "pcms/field/detail/field_data_ops.hpp"
#include "pcms/field/field_data.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/omega_h_array_utils.hpp"

#include <Kokkos_Core.hpp>
#include <Omega_h_comm.hpp>
#include <memory>
#include <span>

namespace pcms::omega_h_meshfields
{

namespace
{
// Functor that flattens component-major 2D data (LayoutLeft) into dof-major
// order.
template <typename T>
struct FlattenFunctor
{
  Rank2View<const T, DeviceMemorySpace> data_;
  Kokkos::View<T*, DeviceMemorySpace> flat_;
  LO row_off_;
  size_t nc_;
  FlattenFunctor(Rank2View<const T, DeviceMemorySpace> d,
                 Kokkos::View<T*, DeviceMemorySpace> f, LO ro, size_t nc)
    : data_(d), flat_(f), row_off_(ro), nc_(nc)
  {
  }
  KOKKOS_INLINE_FUNCTION void operator()(LO local) const
  {
    LO global_dof = row_off_ + local;
    for (size_t c = 0; c < nc_; ++c) {
      flat_(local * nc_ + c) = data_(global_dof, c);
    }
  }
};

// Functor that scatters a flat dof-major buffer back into component-major 2D
// data (LayoutLeft). Inverse of FlattenFunctor; indexes the full destination
// view directly (rather than via Kokkos::subview) because a partial row-range
// subview of a LayoutLeft view is not representable as LayoutLeft/LayoutRight
// (Kokkos falls back to LayoutStride), which Rank2View does not detect.
template <typename T>
struct UnflattenFunctor
{
  Kokkos::View<const T*, DeviceMemorySpace> flat_;
  Rank2View<T, DeviceMemorySpace> data_;
  LO row_off_;
  size_t nc_;
  UnflattenFunctor(Kokkos::View<const T*, DeviceMemorySpace> f,
                   Rank2View<T, DeviceMemorySpace> d, LO ro, size_t nc)
    : flat_(f), data_(d), row_off_(ro), nc_(nc)
  {
  }
  KOKKOS_INLINE_FUNCTION void operator()(LO local) const
  {
    LO global_dof = row_off_ + local;
    for (size_t c = 0; c < nc_; ++c) {
      data_(global_dof, c) = flat_(local * nc_ + c);
    }
  }
};
// The number of DOF holders with ghosts: the nodes of every entity of the
// dimensions with nodes, the rows the backend stores.
inline LO NumHoldersWithGhosts(const MeshFieldsAdapterLayout& layout)
{
  auto& mesh = layout.GetMesh();
  const auto nodes_per_dim = layout.GetNodesPerDim();
  LO count = 0;
  for (int d = 0; d <= mesh.dim(); ++d) {
    count += mesh.nents(d) * nodes_per_dim[d];
  }
  return count;
}

// Functor that writes `entities(k) + offset` to `out(start + k)`.
struct OffsetCopyFunctor
{
  Kokkos::View<const LO*, DeviceMemorySpace> entities_;
  Kokkos::View<LO*, DeviceMemorySpace> out_;
  LO start_;
  LO offset_;
  KOKKOS_INLINE_FUNCTION void operator()(LO k) const
  {
    out_(start_ + k) = entities_(k) + offset_;
  }
};

// The index of each owned DOF holder among the DOF holders with ghosts.
inline Kokkos::View<LO*, DeviceMemorySpace> OwnedHolderIndices(
  const MeshFieldsAdapterLayout& layout)
{
  const auto& geometry =
    static_cast<const omega_h::OmegaHGeometry&>(*layout.GetGeometry());
  auto& mesh = layout.GetMesh();
  const auto nodes_per_dim = layout.GetNodesPerDim();
  Kokkos::View<LO*, DeviceMemorySpace> indices(
    "meshfields_owned_holder_indices",
    static_cast<size_t>(layout.GetNumDofHolder()));
  LO start = 0;
  LO offset = 0;
  for (int d = 0; d <= mesh.dim(); ++d) {
    if (nodes_per_dim[d] == 0) {
      continue;
    }
    const auto owned = omega_h::detail::OwnedEntities(geometry, d);
    const auto n = static_cast<LO>(owned.extent(0));
    Kokkos::parallel_for(
      "MeshFieldsOwnedHolderIndices",
      Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, n),
      OffsetCopyFunctor{owned, indices, start, offset});
    start += n;
    offset += mesh.nents(d);
  }
  PCMS_ALWAYS_ASSERT(start == layout.GetNumDofHolder());
  return indices;
}

} // namespace

template <typename T>
class MeshFieldsFieldData
  : public FieldData<T>
  , public DOFAccess<T>
{
public:
  // Owned values are the stored data. The MeshFields backend holds the values
  // of every DOF holder, owned and ghost, which its evaluator reads: it
  // shares the owned values and gets the ghost values from their owners.
  MeshFieldsFieldData(std::shared_ptr<const MeshFieldsAdapterLayout> layout,
                      ValueBasis basis)
    : layout_(std::move(layout)),
      basis_(std::move(basis)),
      mesh_field_(MakeMeshFieldBackend<T>(*layout_)),
      owned_data_("meshfields_field_data_device",
                  static_cast<size_t>(layout_->GetNumDofHolder()),
                  static_cast<size_t>(layout_->GetNumComponents())),
      owned_holder_indices_(OwnedHolderIndices(*layout_))
  {
    if (!mesh_field_) {
      throw pcms_error(
        "MeshFieldsFieldData does not support this layout/order");
    }
  }

  FieldValueType GetValueType() const override
  {
    return pcms::detail::ValueTypeOfRank(basis_.Rank());
  }
  const ValueBasis& GetValueBasis() const override { return basis_; }

  const DOFAccess<T>* GetDOFAccess() const noexcept override { return this; }
  DOFAccess<T>* GetDOFAccess() noexcept override { return this; }

  Rank2View<const T, DeviceMemorySpace> GetValues() const override
  {
    return MakeConstRank2View(owned_data_);
  }

  void SetValues(Rank2View<const T, DeviceMemorySpace> values) override
  {
    pcms::detail::CopyDeviceRank2ViewToDeviceView(owned_data_, values);
    PublishOwned();
  }

protected:
  void LinearSum(T a, const FieldData<T>& x, T b,
                 const FieldData<T>& y) override
  {
    pcms::detail::LinearSumValues(owned_data_, a, Data(x), b, Data(y));
    PublishOwned();
  }

  void Scale(T c, const FieldData<T>& x) override
  {
    pcms::detail::ScaleValues(owned_data_, c, Data(x));
    PublishOwned();
  }

  void Const(T c) override
  {
    pcms::detail::ConstValues(owned_data_, c);
    PublishOwned();
  }

  void Div(const FieldData<T>& x, const FieldData<T>& y) override
  {
    pcms::detail::DivValues(owned_data_, Data(x), Data(y));
    PublishOwned();
  }

  [[nodiscard]] T DotProdLocal(const FieldData<T>& x) const override
  {
    return pcms::detail::DotProdValues(owned_data_, Data(x));
  }

  [[nodiscard]] T MinLocal() const override
  {
    return pcms::detail::MinValues(owned_data_);
  }

  [[nodiscard]] T MaxLocal() const override
  {
    return pcms::detail::MaxValues(owned_data_);
  }

  [[nodiscard]] T MaxNormLocal() const override
  {
    return pcms::detail::MaxNormValues(owned_data_);
  }

  // Sums over the mesh's ranks. Collective.
  void SumOverRanks(std::span<T> values) const override
  {
    for (auto& value : values) {
      value = static_cast<T>(layout_->GetMesh().comm()->allreduce(
        static_cast<utility::OmegaHValue_t<T>>(value), OMEGA_H_SUM));
    }
  }

  // Maximizes over the mesh's ranks. Collective.
  void MaxOverRanks(std::span<T> values) const override
  {
    for (auto& value : values) {
      value = static_cast<T>(layout_->GetMesh().comm()->allreduce(
        static_cast<utility::OmegaHValue_t<T>>(value), OMEGA_H_MAX));
    }
  }

public:
  std::shared_ptr<MeshFieldBackend<T>> GetMeshFieldBackend() const
  {
    return mesh_field_;
  }

private:
  static const Kokkos::View<T**, DeviceMemorySpace>& Data(const FieldData<T>& x)
  {
    return pcms::detail::OperandOfKind<MeshFieldsFieldData>(x).owned_data_;
  }

  // Writes the owned values into the backend and fills the ghosts from their
  // owners. Collective.
  void PublishOwned()
  {
    SetBackendFromOwned();
    const int nc = layout_->GetNumComponents();
    auto& mesh = layout_->GetMesh();
    const auto nodes_per_dim = layout_->GetNodesPerDim();
    for (int dim = 0; dim <= mesh.dim(); ++dim) {
      if (!nodes_per_dim[dim]) {
        continue;
      }
      // The backend's per-entity data is already dof-major, the order
      // Omega_h's sync_array works in.
      const int width = nodes_per_dim[dim] * nc;
      const size_t len =
        static_cast<size_t>(mesh.nents(dim)) * static_cast<size_t>(width);
      Kokkos::View<T*, DeviceMemorySpace> flat("ghost_sync_flat", len);
      mesh_field_->GetData(Rank1View<T, DeviceMemorySpace>(flat.data(), len),
                           nodes_per_dim[dim], nc, dim);
      utility::SynchronizeOmegaHBlock<T>(mesh, dim, width, flat);
      mesh_field_->SetData(
        Rank1View<const T, DeviceMemorySpace>(flat.data(), len),
        nodes_per_dim[dim], nc, dim);
    }
  }

  // Writes the owned values into the backend's values with ghosts, keeping
  // its ghost values.
  void SetBackendFromOwned()
  {
    if (layout_->GetNumDofHolder() == NumHoldersWithGhosts(*layout_)) {
      SyncBackend(MakeConstRank2View(owned_data_));
      return;
    }
    // Write the owned rows into the backend's values with ghosts, keeping its
    // ghost values.
    auto local = ReadBackend();
    pcms::detail::ScatterRows(MakeConstRank2View(owned_data_),
                              owned_holder_indices_,
                              pcms::MakeRank2View(local));
    SyncBackend(MakeConstRank2View(local));
  }

  // The backend's values of every DOF holder with ghosts, in mesh order.
  Kokkos::View<T**, DeviceMemorySpace> ReadBackend() const
  {
    const auto nodes_per_dim = layout_->GetNodesPerDim();
    const auto nc = static_cast<size_t>(layout_->GetNumComponents());
    auto& mesh = layout_->GetMesh();
    Kokkos::View<T**, DeviceMemorySpace> local(
      "meshfields_local_values",
      static_cast<size_t>(NumHoldersWithGhosts(*layout_)), nc);
    size_t row_offset = 0;
    for (int i = 0; i <= mesh.dim(); ++i) {
      if (!nodes_per_dim[i]) {
        continue;
      }
      const size_t num_rows = static_cast<size_t>(mesh.nents(i)) *
                              static_cast<size_t>(nodes_per_dim[i]);
      const size_t len = num_rows * nc;
      Kokkos::View<T*, DeviceMemorySpace> flat("read_flat", len);
      mesh_field_->GetData(Rank1View<T, DeviceMemorySpace>(flat.data(), len),
                           nodes_per_dim[i], nc, i);
      Kokkos::parallel_for(
        "ReadBackendReorder",
        Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(
          0, static_cast<LO>(num_rows)),
        UnflattenFunctor<T>(flat, pcms::MakeRank2View(local),
                            static_cast<LO>(row_offset), nc));
      row_offset += num_rows;
    }
    return local;
  }

  // Serialization boundary: meshfields' SetData consumes flat node-major
  // spans, so the shaped data is explicitly repacked into a flat node-major
  // staging buffer here — the one place this backend handles flat memory.
  void SyncBackend(Rank2View<const T, DeviceMemorySpace> data)
  {
    auto nodes_per_dim = layout_->GetNodesPerDim();
    auto num_components = layout_->GetNumComponents();
    auto& mesh = layout_->GetMesh();
    // The shaped data may be LayoutLeft (component-major), but SetData
    // expects a flat dof-major span.
    size_t row_offset = 0;
    for (int i = 0; i <= mesh.dim(); ++i) {
      if (nodes_per_dim[i]) {
        size_t num_rows = static_cast<size_t>(mesh.nents(i)) *
                          static_cast<size_t>(nodes_per_dim[i]);
        size_t len = num_rows * static_cast<size_t>(num_components);
        Kokkos::View<T*, DeviceMemorySpace> flat("sync_flat", len);
        Kokkos::parallel_for(
          "SyncBackendReorder",
          Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(
            0, static_cast<LO>(num_rows)),
          FlattenFunctor<T>(data, flat, static_cast<LO>(row_offset),
                            num_components));
        Rank1View<const T, DeviceMemorySpace> subspan(flat.data(), len);
        mesh_field_->SetData(subspan, nodes_per_dim[i], num_components, i);
        row_offset += num_rows;
      }
    }
  }

  std::shared_ptr<const MeshFieldsAdapterLayout> layout_;
  ValueBasis basis_;
  std::shared_ptr<MeshFieldBackend<T>> mesh_field_;
  Kokkos::View<T**, DeviceMemorySpace> owned_data_;
  // the index of each owned DOF holder among the DOF holders with ghosts
  Kokkos::View<const LO*, DeviceMemorySpace> owned_holder_indices_;
};

} // namespace pcms::omega_h_meshfields

#endif // PCMS_BACKENDS_OMEGA_H_MESHFIELDS_FIELD_DATA_HPP
