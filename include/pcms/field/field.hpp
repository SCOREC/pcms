#ifndef PCMS_FIELD_FIELD_HPP
#define PCMS_FIELD_FIELD_HPP

#include "pcms/field/field_data.hpp"
#include "pcms/field/field_layout.hpp"
#include "pcms/field/field_metadata.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

namespace pcms
{

class FunctionSpace;

template <typename>
class TransferOperator;

// Field<T> is the (layout + data) bundle: it pairs coefficient data with the
// FieldLayout that gives the DOF-holder ordering its meaning. It is the
// currency of the communication path and of TransferOperator::Apply; it is NOT
// evaluatable on its own (evaluation semantics live on FunctionSpace).
//
// Fields are created via FunctionSpace::CreateField(). They are move-only
// (unique_ptr member).
template <typename T>
class Field
{
public:
  Field(Field&&) = default;
  Field& operator=(Field&&) = default;
  Field(const Field&) = delete;
  Field& operator=(const Field&) = delete;
  ~Field() = default;

  FieldData<T>& GetData() noexcept { return *data_; }
  const FieldData<T>& GetData() const noexcept { return *data_; }

  const FieldLayout& GetLayout() const noexcept { return *layout_; }

  /// @return the values per DOF holder: the layout's components per
  ///         component of a value in the field's basis
  [[nodiscard]] int NumValues() const
  {
    return layout_->GetNumComponents() /
           data_->GetValueBasis().ComponentsPerValue();
  }
  [[nodiscard]] std::shared_ptr<const FieldLayout> GetLayoutPtr() const noexcept
  {
    return layout_;
  }

  [[nodiscard]] const std::string& GetName() const noexcept
  {
    return metadata_.name;
  }

  /// @return the metadata given at creation, plus what transfers learned
  [[nodiscard]] const FieldMetadata& GetMetadata() const noexcept
  {
    return metadata_;
  }

  // The DOF-holder accessors below read and write the values of the DOF
  // holders this rank owns, shaped [GetNumDofHolder()][component] in owned
  // order, through the data's DOFAccess, and throw if the data has none (e.g.
  // a field of an evaluation-only source). Writes synchronize the backend's
  // other copies and are collective; see DOFAccess. Ghost copies are brought
  // up to date by Synchronize.

  // Copies to the host unless device memory is host memory. The returned view
  // is valid until the next call or until the field is written or destroyed.
  [[nodiscard]] ValueView<const T, HostMemorySpace> GetDOFHolderDataHost() const
  {
    return ValueView<const T, HostMemorySpace>(data_->GetValueBasis(),
                                               ValuesHost());
  }

  [[nodiscard]] ValueView<const T, DeviceMemorySpace> GetDOFHolderData() const
  {
    return ValueView<const T, DeviceMemorySpace>(
      data_->GetValueBasis(), RequireDOFAccess().GetValues());
  }

  void SetDOFHolderDataHost(ValueView<const T, HostMemorySpace> v)
  {
    CheckWriteTag(v.GetBasis());
    CheckWriteExtents(v.GetValues().extent(0), v.GetValues().extent(1));
    SetValuesFromHost(v.GetValues());
  }

  void SetDOFHolderData(ValueView<const T, DeviceMemorySpace> v)
  {
    CheckWriteTag(v.GetBasis());
    CheckWriteExtents(v.GetValues().extent(0), v.GetValues().extent(1));
    RequireDOFAccess().SetValues(v.GetValues());
  }

  // unchecked is needed for optimization in some places, but should generally
  // not be used unless you know what you are doing
  void SetDOFHolderDataUncheckedHost(Rank2View<const T, HostMemorySpace> v)
  {
    SetValuesFromHost(v);
  }

  // unchecked is needed for optimization in some places, but should generally
  // not be used unless you know what you are doing
  void SetDOFHolderDataUnchecked(Rank2View<const T, DeviceMemorySpace> v)
  {
    RequireDOFAccess().SetValues(v);
  }

  // Bring the backend's copies of DOF holders other ranks own (e.g. Omega_h
  // ghosts) up to date with their owners' values. Collective; a no-op for
  // non-distributed fields.
  void Synchronize() { data_->Synchronize(); }

protected:
  Field(FieldMetadata metadata, std::shared_ptr<const FieldLayout> layout,
        std::unique_ptr<FieldData<T>> data)
    : metadata_(std::move(metadata)),
      layout_(std::move(layout)),
      data_(std::move(data))
  {
  }

  void CheckWriteTag(const ValueBasis& basis) const
  {
    if (basis != data_->GetValueBasis()) {
      throw pcms_error(
        "Field::SetDOFHolderData: the written view's declared value "
        "type/basis does not match this field's declaration (use the "
        "Unchecked overload only for untagged wire/raw data)" +
        detail::UnitsMismatch(basis, data_->GetValueBasis()));
    }
  }

  void CheckWriteExtents(size_t num_holders, size_t num_components) const
  {
    if (num_holders != static_cast<size_t>(layout_->GetNumDofHolder()) ||
        num_components != static_cast<size_t>(layout_->GetNumComponents())) {
      throw std::invalid_argument(
        "Field::SetDOFHolderData: the written view is shaped [" +
        std::to_string(num_holders) + "][" + std::to_string(num_components) +
        "] but this field's layout is [" +
        std::to_string(layout_->GetNumDofHolder()) + "][" +
        std::to_string(layout_->GetNumComponents()) + "]");
    }
  }

  const DOFAccess<T>& RequireDOFAccess() const
  {
    const auto* access = data_->GetDOFAccess();
    if (access == nullptr) {
      throw pcms_error("Field '" + metadata_.name +
                       "': its values are not accessible through PCMS (the "
                       "field data provides no DOFAccess)");
    }
    return *access;
  }

  DOFAccess<T>& RequireDOFAccess()
  {
    return const_cast<DOFAccess<T>&>(std::as_const(*this).RequireDOFAccess());
  }

  Rank2View<const T, HostMemorySpace> ValuesHost() const
  {
    const auto values = RequireDOFAccess().GetValues();
    if constexpr (std::is_same_v<HostMemorySpace, DeviceMemorySpace>) {
      return values;
    } else {
      // Stage in a device view of the default layout so the copy to the
      // host handles whatever layout the backend's view carries.
      Kokkos::View<T**, DeviceMemorySpace> staged(
        Kokkos::view_alloc(Kokkos::WithoutInitializing, "owned_values_staged"),
        values.extent(0), values.extent(1));
      detail::CopyDeviceRank2ViewToRank2View(MakeRank2View(staged), values);
      if (host_values_.extent(0) != values.extent(0) ||
          host_values_.extent(1) != values.extent(1)) {
        host_values_ = Kokkos::View<T**, HostMemorySpace>(
          Kokkos::view_alloc(Kokkos::WithoutInitializing, "owned_values_host"),
          values.extent(0), values.extent(1));
      }
      DeepCopyMismatchLayouts(host_values_, staged);
      return MakeConstRank2View(host_values_);
    }
  }

  void SetValuesFromHost(Rank2View<const T, HostMemorySpace> values)
  {
    if constexpr (std::is_same_v<HostMemorySpace, DeviceMemorySpace>) {
      RequireDOFAccess().SetValues(values);
    } else {
      Kokkos::View<T**, DeviceMemorySpace> staged(
        Kokkos::view_alloc(Kokkos::WithoutInitializing, "owned_values_staged"),
        values.extent(0), values.extent(1));
      detail::CopyHostRank2ViewToDeviceView(staged, values);
      RequireDOFAccess().SetValues(MakeConstRank2View(staged));
    }
  }

  friend class FieldFactory;
  friend class FunctionSpace;

private:
  FieldMetadata metadata_;
  std::shared_ptr<const FieldLayout> layout_;
  std::unique_ptr<FieldData<T>> data_;
  // Host copy backing GetDOFHolderDataHost when device memory is not host
  // memory; reused, so earlier host views stay valid.
  mutable Kokkos::View<T**, HostMemorySpace> host_values_;
};

// Function<T> is a Field that additionally knows its FunctionSpace, so it can
// be evaluated and used to build transfer operators. It is-a Field so the
// communication path (FieldCommunicator holds Field&) and
// TransferOperator::Apply(const Field&) bind a Function slice-free. It adds no
// virtuals: moving a Function into a Field slot (e.g. AddField(Field&&))
// intentionally slices off the space reference, leaving a valid comm-only
// Field.
template <typename T>
class Function : public Field<T>
{
public:
  Function(Function&&) = default;
  Function& operator=(Function&&) = default;
  Function(const Function&) = delete;
  Function& operator=(const Function&) = delete;

  const FunctionSpace& GetSpace() const noexcept { return *space_; }
  std::shared_ptr<const FunctionSpace> GetSpacePtr() const noexcept
  {
    return space_;
  }

protected:
  Function(FieldMetadata metadata, std::shared_ptr<const FieldLayout> layout,
           std::unique_ptr<FieldData<T>> data,
           std::shared_ptr<const FunctionSpace> space)
    : Field<T>(std::move(metadata), std::move(layout), std::move(data)),
      space_(std::move(space))
  {
  }

  friend class FunctionSpace;

private:
  std::shared_ptr<const FunctionSpace> space_;
};

using FieldVariant = std::variant<Field<int8_t>, Field<int32_t>, Field<int64_t>,
                                  Field<float>, Field<double>>;

using FunctionVariant =
  std::variant<Function<int8_t>, Function<int32_t>, Function<int64_t>,
               Function<float>, Function<double>>;

} // namespace pcms

#endif // PCMS_FIELD_FIELD_HPP
