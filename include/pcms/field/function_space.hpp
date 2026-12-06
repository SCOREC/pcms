#ifndef PCMS_FIELD_FUNCTION_SPACE_HPP
#define PCMS_FIELD_FUNCTION_SPACE_HPP

#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/coordinate_view.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/field_data.hpp"
#include "pcms/field/field_factory.hpp"
#include "pcms/field/field_layout.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/field/out_of_bounds_policy.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/geometry/quadrature.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <variant>
#include <string>

namespace pcms
{

// A FunctionSpace is an evaluatable field space: the layout of its fields, the
// evaluator source that evaluates them at points, and the coordinate
// interpretation. It produces Functions (a Field bound to this space).
class FunctionSpace
  : public PointEvaluatorFactory
  , public std::enable_shared_from_this<FunctionSpace>
{
public:
  /// A function space from its components. Own it by std::shared_ptr:
  /// functions co-own their space. Backends build spaces this way; users call
  /// the Create* factories.
  /// @param layout the layout of the space's fields
  /// @param evaluator the evaluator source that evaluates the fields at
  ///        points, or null for a space whose fields are not evaluated at
  ///        points
  /// @param geometry the geometry the space is on: the evaluator source's,
  ///        when there is one
  /// @param natural the space's quadrature on a geometry (GetQuadrature), or
  ///        empty for a space without one
  /// @throws pcms_error if `geometry` is null or is not the evaluator
  ///         source's geometry
  explicit FunctionSpace(
    std::shared_ptr<const FieldLayout> layout,
    std::shared_ptr<const PointEvaluatorFactory> evaluator,
    std::shared_ptr<const Geometry> geometry,
    std::function<Quadrature(const std::shared_ptr<const Geometry>&)> natural =
      {})
    : layout_(std::move(layout)),
      evaluator_(std::move(evaluator)),
      geometry_(std::move(geometry)),
      natural_(std::move(natural))
  {
    if (geometry_ == nullptr) {
      throw pcms_error("FunctionSpace: the geometry must not be null");
    }
    if (evaluator_ != nullptr && evaluator_->GetGeometry() != geometry_) {
      throw pcms_error("FunctionSpace: the geometry must be the evaluator "
                       "source's geometry");
    }
  }

  /// @return the geometry the space is created on
  [[nodiscard]] std::shared_ptr<const Geometry> GetGeometry()
    const noexcept override
  {
    return geometry_;
  }

  [[nodiscard]] std::shared_ptr<const FieldLayout> GetLayout() const noexcept
  {
    return layout_;
  }

  /// @return the geometry's coordinate system
  [[nodiscard]] const std::shared_ptr<const CoordinateSystem>&
  GetCoordinateSystem() const noexcept
  {
    return geometry_->GetCoordinateSystem();
  }

  /// @return the DOF holders' positions in the geometry's coordinate system
  [[nodiscard]] CoordinateView<DeviceMemorySpace> GetDOFHolderCoordinates()
    const;

  /// @brief The space's natural quadrature on its geometry, which
  ///        should be exact for the product of two functions in this space
  /// @throws pcms_error if the space has none
  [[nodiscard]] const Quadrature& GetQuadrature() const;

  /// @return whether the space has a natural quadrature
  [[nodiscard]] bool HasQuadrature() const noexcept
  {
    return static_cast<bool>(natural_);
  }

  /// @return whether the space's evaluator source supports `op`, or `op` is
  ///         a covariant (partial) derivative and the source supports the
  ///         partial (covariant) derivative of the same order, which the
  ///         space converts by the connection of its coordinate system
  [[nodiscard]] bool Supports(DifferentialOperator op) const noexcept override;

  /// @return whether the space's evaluator source has nodal DOFs
  [[nodiscard]] bool HasNodalDOFs() const noexcept override
  {
    return evaluator_ != nullptr && evaluator_->HasNodalDOFs();
  }

  /// @return the evaluator source's degree, or -1 without one
  [[nodiscard]] int ReproducedPolynomialDegree() const noexcept override
  {
    return evaluator_ != nullptr ? evaluator_->ReproducedPolynomialDegree()
                                 : -1;
  }

  ~FunctionSpace() noexcept override = default;

  /// @brief Creates a Function whose values are in `basis`; an unset system
  ///        is the space's, an unset scaling Physical on an orthonormal
  ///        system.
  /// @param metadata its name and duality
  /// @throws pcms_error if the space is not owned by a std::shared_ptr, or
  ///         the basis does not fit the space's number of components
  template <typename T>
  [[nodiscard]] Function<T> CreateFunction(FieldMetadata metadata,
                                           ValueBasis basis = {}) const;

  /// @brief CreateFunction with the metadata of a field named `name`.
  template <typename T>
  [[nodiscard]] Function<T> CreateFunction(std::string name = "",
                                           ValueBasis basis = {}) const;

  // Expert API: wrap externally constructed field data into a Function for this
  // space. The space validates backend-specific field-data type and storage
  // size compatibility.
  /// @throws pcms_error if the space is not owned by a std::shared_ptr
  template <typename T>
  [[nodiscard]] Function<T> CreateFunction(
    FieldMetadata metadata, std::unique_ptr<FieldData<T>> data) const;

protected:
  /// @brief Creates the data of a field of this space.
  /// @throws pcms_error for an invalid storage_type
  [[nodiscard]] virtual FieldDataVariant CreateFieldData(
    Type storage_type, ValueBasis basis) const;

  /// @brief Checks wrapped field data based on backend requirements
  /// @throws pcms_error if the data is not a field data of this space
  virtual void ValidateFieldData(const FieldDataVariant& data) const;

  /// @return the kind's name and version in a description
  /// @throws pcms_error unless the kind is describable
  [[nodiscard]] virtual detail::DescriptionKind DescribedKind() const;

  /// @brief Writes the arguments the space was created with
  /// @throws pcms_error unless the kind is describable
  virtual void Describe(detail::DescriptionWriter& writer) const;

private:
  friend struct detail::DescriptionAccess;

  /// @brief Creates the evaluator through the evaluator source.
  /// @throws pcms_error if the space has no evaluator source
  PointEvaluatorVariant CreatePointEvaluatorImpl(
    Type value_type, std::shared_ptr<const BoundPoints> bound,
    DifferentialOperator op) const override;

  /// @throws pcms_error if the space is not owned by a std::shared_ptr
  std::shared_ptr<const FunctionSpace> Owner() const;

  template <typename T>
  static Field<T> WrapField(std::shared_ptr<const FieldLayout> layout,
                            std::unique_ptr<FieldData<T>> data)
  {
    return Field<T>(FieldMetadata{}, std::move(layout), std::move(data));
  }

  template <typename T>
  static Function<T> WrapFunction(FieldMetadata metadata,
                                  std::shared_ptr<const FieldLayout> layout,
                                  std::unique_ptr<FieldData<T>> data,
                                  std::shared_ptr<const FunctionSpace> space)
  {
    return Function<T>(std::move(metadata), std::move(layout), std::move(data),
                       std::move(space));
  }

  [[nodiscard]] std::shared_ptr<const BoundPoints> BindDOFHolders() const;

  FieldVariant CreateFieldImpl(Type storage_type, ValueBasis basis) const;

  FieldVariant CreateFieldImpl(FieldDataVariant data) const;

  std::shared_ptr<const FieldLayout> layout_;
  std::shared_ptr<const PointEvaluatorFactory> evaluator_;
  std::shared_ptr<const Geometry> geometry_;
  std::function<Quadrature(const std::shared_ptr<const Geometry>&)> natural_;
  mutable std::optional<Quadrature> quadrature_;
  // The DOF holders bound through the geometry's parameter map, if it has
  // one, bound once, lazily; the space is const and shared, hence the
  // once_flag. These are the mutable members and they are a cache.
  mutable std::once_flag holders_once_;
  mutable std::shared_ptr<const BoundPoints> holders_;
};

template <typename T>
Function<T> FunctionSpace::CreateFunction(FieldMetadata metadata,
                                          ValueBasis basis) const
{
  static_assert(detail::is_supported_field_type_v<T>,
                "T is not a supported field type");
  auto owner = Owner();
  Field<T> field = std::get<Field<T>>(CreateFieldImpl(
    detail::TypeEnumFromType<T>(),
    detail::CreationBasis(GetCoordinateSystem(),
                          GetLayout()->GetNumComponents(), std::move(basis))));
  return WrapFunction<T>(std::move(metadata), std::move(field.layout_),
                         std::move(field.data_), std::move(owner));
}

template <typename T>
Function<T> FunctionSpace::CreateFunction(std::string name,
                                          ValueBasis basis) const
{
  return CreateFunction<T>(FieldMetadata{.name = std::move(name)},
                           std::move(basis));
}

template <typename T>
Function<T> FunctionSpace::CreateFunction(
  FieldMetadata metadata, std::unique_ptr<FieldData<T>> data) const
{
  static_assert(detail::is_supported_field_type_v<T>,
                "T is not a supported field type");
  auto owner = Owner();
  if (!data) {
    throw pcms_error("FunctionSpace::CreateFunction: data must not be null");
  }
  detail::ValidateValueSemantics(data->GetValueBasis(),
                                 GetLayout()->GetNumComponents());
  Field<T> field =
    std::get<Field<T>>(CreateFieldImpl(FieldDataVariant{std::move(data)}));
  return WrapFunction<T>(std::move(metadata), std::move(field.layout_),
                         std::move(field.data_), std::move(owner));
}

} // namespace pcms

#endif // PCMS_FIELD_FUNCTION_SPACE_HPP
