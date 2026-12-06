// Part of pcms/field/value_view.hpp, which includes it after the declarations
// it needs.
#include "pcms/field/value_view.hpp"
#ifndef PCMS_FIELD_DETAIL_VALUE_VIEW_HPP
#define PCMS_FIELD_DETAIL_VALUE_VIEW_HPP

#include <memory>
#include <string>

namespace pcms::detail
{

[[nodiscard]] inline FieldValueType ValueTypeOfRank(int rank)
{
  switch (rank) {
    case 0: return FieldValueType::Scalar;
    case 1: return FieldValueType::Vector;
    case 2: return FieldValueType::Tensor;
    default: break;
  }
  throw pcms_error("ValueTypeOfRank: no FieldValueType label for rank " +
                   std::to_string(rank));
}

/// @return "" unless `a` and `b` have units that differ, else how they differ
[[nodiscard]] inline std::string UnitsMismatch(const ValueBasis& a,
                                               const ValueBasis& b)
{
  if (!a.units || !b.units || *a.units == *b.units) {
    return "";
  }
  return ": units [" + a.units->ToString() + "] and [" + b.units->ToString() +
         (SameDimensions(*a.units, *b.units)
            ? "] differ in scale or offset, which this call does not convert"
            : "] have different dimensions");
}

/// Gate for a tagged write: throws pcms_error unless the basis the caller
/// claimed on the output view is the basis the callee is about to write.
/// @param context callee name used to prefix the error message
/// @param claimed basis tagged onto the caller-supplied output view
/// @param written basis the callee actually writes
inline void CheckWrittenValueBasis(const char* context,
                                   const ValueBasis& claimed,
                                   const ValueBasis& written)
{
  if (claimed != written) {
    throw pcms_error(std::string(context) +
                     ": the output view's declared value type/basis does not "
                     "match the basis this call writes" +
                     UnitsMismatch(claimed, written));
  }
}

inline void ValidateValueBasis(const ValueBasis& basis)
{
  if (basis.kind == ValueKind::Coordinates &&
      (basis.Rank() != 0 || basis.system == nullptr)) {
    throw pcms_error("ValidateValueBasis: coordinates are points of a "
                     "coordinate system, with no variance");
  }
  if (basis.kind == ValueKind::Components && basis.Rank() == 0) {
    throw pcms_error("ValidateValueBasis: components have a rank of at least "
                     "1");
  }
  if (basis.Rank() == 0) {
    return;
  }
  if (!basis.scaling) {
    throw pcms_error("ValidateValueBasis: vector and tensor values state "
                     "their scaling");
  }
  if (basis.Rank() > 2) {
    throw pcms_error("ValidateValueBasis: rank-" +
                     std::to_string(basis.Rank()) +
                     " values are not yet supported (maximum supported rank "
                     "is 2)");
  }
  if (basis.system == nullptr) {
    throw pcms_error(
      "ValidateValueBasis: Vector/Tensor values require a basis coordinate "
      "system");
  }
}

/// @brief Checks that `num_components` holds blocks of the components of a
///        value in `basis`; coordinates take one block.
inline void ValidateValueSemantics(const ValueBasis& basis, int num_components)
{
  ValidateValueBasis(basis);
  if (basis.kind == ValueKind::Coordinates &&
      num_components != basis.system->Dimension()) {
    throw pcms_error("ValidateValueSemantics: coordinates of '" +
                     std::string(basis.system->Kind()) + "' require " +
                     std::to_string(basis.system->Dimension()) +
                     " components, got " + std::to_string(num_components));
  }
  const int expected = basis.ComponentsPerValue();
  if (num_components % expected != 0) {
    throw pcms_error(
      "ValidateValueSemantics: rank-" + std::to_string(basis.Rank()) +
      " values" +
      (basis.Rank() > 0
         ? " on coordinate system '" + std::string(basis.system->Kind()) + "'"
         : std::string()) +
      " require a multiple of " + std::to_string(expected) +
      " components, got " + std::to_string(num_components));
  }
}

/// @brief The basis of a new field of `num_components` components: an unset
///        system is the space's; an unset scaling is Physical where the
///        system is orthonormal. Scalars have no scaling.
/// @throws pcms_error if a vector or tensor on a system that is not
///         orthonormal does not state its scaling, or as
///         ValidateValueSemantics
inline ValueBasis CreationBasis(
  const std::shared_ptr<const CoordinateSystem>& space_system,
  int num_components, ValueBasis basis)
{
  if (basis.Rank() == 0) {
    basis.scaling.reset();
  } else if (basis.system == nullptr) {
    basis.system = space_system;
  }
  if (basis.Rank() > 0 && !basis.scaling) {
    if (!basis.system->IsOrthonormal()) {
      throw pcms_error(
        "CreateFunction: physical and natural components differ on coordinate "
        "system '" +
        std::string(basis.system->Kind()) +
        "', so the scaling must be stated (set ValueBasis::scaling to "
        "ComponentScaling::Physical or ComponentScaling::Natural)");
    }
    basis.scaling = ComponentScaling::Physical;
  }
  ValidateValueSemantics(basis, num_components);
  return basis;
}

namespace value_view
{

// throws unless a derivative of values in `stored` along `system` is defined
inline void CheckDerivative(const char* caller, const ValueBasis& stored,
                            const CoordinateSystem* system)
{
  if (system == nullptr) {
    throw pcms_error(std::string(caller) +
                     ": derivatives require a coordinate system");
  }
  if (stored.Rank() >= 2) {
    throw pcms_error(std::string(caller) + ": the derivative of rank-" +
                     std::to_string(stored.Rank()) +
                     " values has a rank above the supported 2");
  }
  if (stored.Rank() > 0 &&
      (stored.system == nullptr || *stored.system != *system)) {
    throw pcms_error(std::string(caller) + ": the components of a rank-" +
                     std::to_string(stored.Rank()) +
                     " value are differentiated in their own coordinate "
                     "system only");
  }
}

} // namespace value_view

/// @brief Basis of the covariant derivative of values stored in `stored`.
///
/// Component (j..., i) is the covariant derivative along coordinate i of
/// stored component (j...). The appended index has the scaling of `stored`;
/// for scalars it is physical if the system is orthonormal, else natural.
/// @param stored basis of the differentiated values
/// @param system coordinate system of the derivatives
/// @return the stored basis with one covariant index appended, of kind
///         Tensor and without units; the parity is the stored basis's
/// @throws pcms_error if `system` is null, `stored` is of kind Components or
///         has rank 2 or more, or has rank 1 in another system
[[nodiscard]] inline ValueBasis CovariantDerivativeBasis(
  const ValueBasis& stored, std::shared_ptr<const CoordinateSystem> system)
{
  value_view::CheckDerivative("CovariantDerivativeBasis", stored, system.get());
  if (stored.kind == ValueKind::Components) {
    throw pcms_error("CovariantDerivativeBasis: values of kind Components "
                     "have no covariant derivative");
  }
  ValueBasis basis = stored;
  if (stored.Rank() == 0) {
    basis.scaling = system->IsOrthonormal() ? ComponentScaling::Physical
                                            : ComponentScaling::Natural;
  }
  basis.system = std::move(system);
  basis.variance = stored.variance.WithCovariantIndexAppended();
  basis.kind = ValueKind::Tensor;
  basis.units.reset();
  return basis;
}

/// @brief Basis of the partial derivatives of the components of values
///        stored in `stored` along the coordinates of `system`.
///
/// Component (j..., i) is d (stored component j...) / d x^i.
/// @param stored basis of the differentiated values
/// @param system coordinate system of the derivatives
/// @return a basis of kind Components of one rank more, with the scaling of
///         `stored` (natural for scalars), without units; the parity is the
///         stored basis's
/// @throws pcms_error if `system` is null, or `stored` has rank 2 or more, or
///         rank 1 in another system
[[nodiscard]] inline ValueBasis PartialDerivativeBasis(
  const ValueBasis& stored, std::shared_ptr<const CoordinateSystem> system)
{
  value_view::CheckDerivative("PartialDerivativeBasis", stored, system.get());
  ValueBasis basis = stored;
  if (stored.Rank() == 0) {
    basis.scaling = ComponentScaling::Natural;
  }
  basis.system = std::move(system);
  basis.variance = stored.variance.WithCovariantIndexAppended();
  basis.kind = ValueKind::Components;
  basis.units.reset();
  return basis;
}

} // namespace pcms::detail

#endif // PCMS_FIELD_DETAIL_VALUE_VIEW_HPP
