#include "pcms/backends/mfem/field_data.hpp"

#include "pcms/utility/arrays.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/profile.hpp"

namespace pcms::mfem
{

MFEMVertexFieldData::MFEMVertexFieldData(::mfem::ParFiniteElementSpace& pfes,
                                         ::mfem::ParGridFunction& gf,
                                         ValueBasis basis)
  : pfes_(pfes),
    gf_(gf),
    basis_(std::move(basis)),
    host_data_("mfem_field_data_host", pfes.GetTrueVSize(), 1),
    device_data_("mfem_field_data_device", pfes.GetTrueVSize(), 1)
{
  PCMS_ALWAYS_ASSERT(pfes_.GetVDim() == 1);
  if (basis_.Rank() != 0) {
    throw pcms_error("MFEMVertexFieldData: only scalar fields are supported");
  }
  ::mfem::Array<int> vdofs;
  for (int v = 0; v < pfes_.GetNDofs(); ++v) {
    pfes_.GetVertexDofs(v, vdofs);
    PCMS_ALWAYS_ASSERT(vdofs.Size() == 1);
    const int lt = pfes_.GetLocalTDofNumber(vdofs[0]);
    if (lt >= 0) {
      row_true_dofs_.push_back(lt);
    }
  }
  PCMS_ALWAYS_ASSERT(static_cast<int>(row_true_dofs_.size()) ==
                     pfes_.GetTrueVSize());
}

FieldValueType MFEMVertexFieldData::GetValueType() const
{
  return pcms::detail::ValueTypeOfRank(basis_.Rank());
}

const ValueBasis& MFEMVertexFieldData::GetValueBasis() const
{
  return basis_;
}

Rank2View<const Real, HostMemorySpace> MFEMVertexFieldData::GatherHost() const
{
  PCMS_FUNCTION_TIMER;
  ::mfem::Vector true_values(pfes_.GetTrueVSize());
  gf_.GetTrueDofs(true_values);
  for (size_t o = 0; o < row_true_dofs_.size(); ++o) {
    host_data_(o, 0) = static_cast<Real>(true_values[row_true_dofs_[o]]);
  }
  return MakeConstRank2View(host_data_);
}

void MFEMVertexFieldData::ScatterHost(
  Rank2View<const Real, HostMemorySpace> data)
{
  PCMS_FUNCTION_TIMER;
  const int n = pfes_.GetTrueVSize();
  PCMS_ALWAYS_ASSERT(static_cast<int>(data.extent(0)) == n);
  PCMS_ALWAYS_ASSERT(data.extent(1) == 1);
  ::mfem::Vector true_values(n);
  for (size_t o = 0; o < row_true_dofs_.size(); ++o) {
    true_values[row_true_dofs_[o]] = static_cast<double>(data(o, 0));
  }
  gf_.SetFromTrueDofs(true_values);
}

Rank2View<const Real, DeviceMemorySpace> MFEMVertexFieldData::GetValues() const
{
  GatherHost();
  DeepCopyMismatchLayouts(device_data_, host_data_);
  return MakeConstRank2View(device_data_);
}

void MFEMVertexFieldData::SetValues(
  Rank2View<const Real, DeviceMemorySpace> data)
{
  pcms::detail::CopyDeviceRank2ViewToDeviceView(device_data_, data);
  DeepCopyMismatchLayouts(host_data_, device_data_);
  ScatterHost(MakeConstRank2View(host_data_));
}

} // namespace pcms::mfem
