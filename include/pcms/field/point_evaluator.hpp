#ifndef PCMS_FIELD_POINT_EVALUATOR_HPP
#define PCMS_FIELD_POINT_EVALUATOR_HPP

#include "pcms/field/differential_operator.hpp"
#include "pcms/field/detail/value_transform.hpp"
#include "pcms/field/field_layout.hpp"
#include "pcms/geometry/bound_points.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/field/value_array.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/detail/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <type_traits>
#include "pcms/field/detail/point_evaluator.hpp"
#include <memory>
#include <variant>
#include <vector>

namespace pcms
{

template <typename T>
class Field;

template <typename T, typename LayoutPolicy>
class PointEvaluator;
} // namespace pcms

#include "pcms/field/detail/evaluate_transpose.hpp"

namespace pcms
{

/// @brief Evaluates fields at the points of a BoundPoints.
///
/// Created by PointEvaluatorFactory::CreatePointEvaluator. EvaluateImpl writes
/// the rows of the BoundPoints's FoundPoints() in NativeBasis(stored basis of
/// the field); Evaluate re-expresses them in OutputBasis(stored basis), and
/// EvaluateInBasis in the basis of its output, through the BoundPoints.
/// The output has one row per query point and the field's number of
/// components times the coordinate dimension per added index as columns. In
/// OutOfBoundsMode::FILL, the rows of MissingPoints() are set to the fill
/// value.
/// @tparam T field value type
/// @tparam LayoutPolicy layout of the output view
template <typename T,
          typename LayoutPolicy =
            detail::default_layout_for_memory_space_t<DeviceMemorySpace>>
class PointEvaluator
{
public:
  /// Writes the field's values at the query points into `values`.
  /// @param field a field of a compatible space; today that is the space
  ///        this evaluator was created from (a field of its layout), or any
  ///        field for an evaluator that accepts every layout
  /// @param values output, tagged with OutputBasis of the field's basis
  /// @throws std::invalid_argument if `values` is not shaped
  ///         [NumPoints()][number of output components]
  /// @throws pcms_error if `values` does not claim the basis this evaluator
  ///         writes for the field, or if the evaluator accepts the fields of
  ///         one layout and `field` is not one of them
  void Evaluate(const Field<T>& field,
                ValueView<T, DeviceMemorySpace, LayoutPolicy> values) const
  {
    const ValueBasis written = OutputBasis(field.GetData().GetValueBasis());
    detail::CheckWrittenValueBasis("PointEvaluator::Evaluate",
                                   values.GetBasis(), written);
    EvaluateIn("PointEvaluator::Evaluate", field,
               ValueView<T, DeviceMemorySpace, LayoutPolicy>(
                 written, values.GetValues()));
  }

  /// Writes the field's values at the query points into `values`, in the
  /// basis `values` is tagged with.
  /// @throws pcms_error as Evaluate, or if that basis cannot be reached from
  ///         OutputBasis of the field's basis at the BoundPoints
  void EvaluateInBasis(
    const Field<T>& field,
    ValueView<T, DeviceMemorySpace, LayoutPolicy> values) const
  {
    EvaluateIn("PointEvaluator::EvaluateInBasis", field, values);
  }

  /// @return the field's values at the query points, in
  ///         OutputBasis(field)
  /// @throws pcms_error as Evaluate
  [[nodiscard]] ValueArray<T, DeviceMemorySpace, LayoutPolicy> Evaluate(
    const Field<T>& field) const
  {
    auto values = CreateOutput(field);
    Evaluate(field, values);
    return values;
  }

  /// @return the field's values at the query points, in `basis` as
  ///         CreateOutput(field, basis) sets it
  /// @throws pcms_error as CreateOutput and EvaluateInBasis
  [[nodiscard]] ValueArray<T, DeviceMemorySpace, LayoutPolicy> EvaluateInBasis(
    const Field<T>& field, ValueBasis basis) const
  {
    auto values = CreateOutput(field, std::move(basis));
    EvaluateInBasis(field, values);
    return values;
  }

  /// @return zeros shaped and tagged as Evaluate's output for `field`
  /// @throws pcms_error if the operator is not supported for the field
  [[nodiscard]] ValueArray<T, DeviceMemorySpace, LayoutPolicy> CreateOutput(
    const Field<T>& field) const
  {
    return CreateOutput(field, OutputBasis(field));
  }

  /// @return zeros shaped as EvaluateInBasis's output for `field` in
  ///         `basis`; an unset system of `basis` is the query points'
  /// @throws pcms_error if `basis` is not a valid basis or cannot be reached
  ///         from OutputBasis(field) at the query points
  [[nodiscard]] ValueArray<T, DeviceMemorySpace, LayoutPolicy> CreateOutput(
    const Field<T>& field, ValueBasis basis) const
  {
    if (basis.Rank() > 0 && basis.system == nullptr) {
      basis.system = bound_->GetCoordinateSystem();
    }
    detail::ValidateValueBasis(basis);
    Conversion("PointEvaluator::CreateOutput",
               NativeBasis(field.GetData().GetValueBasis()), basis);
    const auto columns = static_cast<std::size_t>(field.NumValues()) *
                         static_cast<std::size_t>(basis.ComponentsPerValue());
    return {std::move(basis), static_cast<std::size_t>(NumPoints()), columns};
  }

  /// @return whether EvaluateTranspose and the Value operator are supported
  [[nodiscard]] virtual bool SupportsTranspose() const noexcept
  {
    return false;
  }

  /// @brief Writes the transpose of the evaluation into a functional:
  ///        functional = E^T values, with E the map from a field's DOFs to
  ///        its values at the points, summed over the ranks (collective).
  /// @param values shaped and tagged as Evaluate's output for a field of the
  ///        functional's basis
  /// @param functional a field of the evaluator's layout, overwritten
  /// @throws pcms_error if the transpose is not supported, `functional` is
  ///         not of the evaluator's layout or `values` has another basis
  /// @throws std::invalid_argument if `values` is not shaped like
  ///         Evaluate's output
  void EvaluateTranspose(
    ValueView<const T, DeviceMemorySpace, LayoutPolicy> values,
    Field<T>& functional) const
  {
    TransposeChecked("PointEvaluator::EvaluateTranspose", values, functional,
                     T{}, true);
  }

  /// @brief EvaluateTranspose of values in the basis they are tagged with:
  ///        the transpose of EvaluateInBasis.
  /// @throws pcms_error as EvaluateTranspose, or if that basis cannot be
  ///         reached from OutputBasis of the functional's basis
  void EvaluateTransposeInBasis(
    ValueView<const T, DeviceMemorySpace, LayoutPolicy> values,
    Field<T>& functional) const
  {
    TransposeChecked("PointEvaluator::EvaluateTransposeInBasis", values,
                     functional, T{}, false);
  }

  /// @return number of query points
  [[nodiscard]] LO NumPoints() const noexcept { return bound_->NumPoints(); }

  /// @return the columns of Evaluate's output for `field`
  [[nodiscard]] int NumOutputComponents(const Field<T>& field) const
  {
    return field.NumValues() *
           OutputBasis(field.GetData().GetValueBasis()).ComponentsPerValue();
  }

  /// @param stored value basis of the evaluated field
  /// @return value basis Evaluate writes for `stored`: `stored` with the
  ///         operator's indices, in the query points' coordinate system if
  ///         it is in the system of a geometry of the bind and not of kind
  ///         Components
  /// @throws pcms_error if the operator is not supported for `stored`
  [[nodiscard]] ValueBasis OutputBasis(const ValueBasis& stored) const
  {
    ValueBasis basis = NativeBasis(stored);
    const auto on = [&](const Geometry& geometry) {
      return detail::SameCoordinateSystem(basis.system,
                                          geometry.GetCoordinateSystem());
    };
    if (basis.Rank() > 0 && basis.kind != ValueKind::Components &&
        (on(detail::LeafGeometry(*bound_)) ||
         std::ranges::any_of(detail::Levels(*bound_),
                             [&](const auto& l) { return on(*l.geometry); }))) {
      basis.system = bound_->GetCoordinateSystem();
    }
    return basis;
  }

  /// @return OutputBasis of the field's basis
  [[nodiscard]] ValueBasis OutputBasis(const Field<T>& field) const
  {
    return OutputBasis(field.GetData().GetValueBasis());
  }

  /// @return the operator this evaluator applies
  [[nodiscard]] DifferentialOperator Operator() const noexcept { return op_; }

  /// @return the layout whose fields Evaluate accepts, or null for any
  [[nodiscard]] const std::shared_ptr<const FieldLayout>& AcceptedLayout()
    const noexcept
  {
    return accepted_layout_;
  }

  /// @return indices of the query points whose rows Evaluate sets to the fill
  ///         value; empty unless the policy is OutOfBoundsMode::FILL
  [[nodiscard]] Kokkos::View<const LO*, DeviceMemorySpace> FilledPoints()
    const noexcept
  {
    if (bound_->Policy().mode != OutOfBoundsMode::FILL) {
      return {};
    }
    return bound_->MissingPoints();
  }

  virtual ~PointEvaluator() noexcept = default;

protected:
  /// @param bound BoundPoints of the query points; not null
  /// @param op the operator this evaluator applies
  /// @param accepted_layout the layout whose fields EvaluateImpl can read, or
  ///        null to accept any field (layout-agnostic evaluators)
  explicit PointEvaluator(
    std::shared_ptr<const BoundPoints> bound,
    DifferentialOperator op = DifferentialOperator::Value,
    std::shared_ptr<const FieldLayout> accepted_layout = nullptr)
    : bound_(std::move(bound)),
      op_(op),
      accepted_layout_(std::move(accepted_layout))
  {
  }

  /// @return the BoundPoints of the query points
  [[nodiscard]] const BoundPoints& Bound() const noexcept { return *bound_; }

  /// @param stored value basis of the evaluated field
  /// @return value basis EvaluateImpl writes for `stored`: `stored` with the
  ///         operator's indices, in the geometry's coordinate system
  /// @throws pcms_error if the operator is not supported for `stored`
  [[nodiscard]] virtual ValueBasis NativeBasis(const ValueBasis& stored) const
  {
    if (op_ == DifferentialOperator::Value) {
      return stored;
    }
    if (op_ == DifferentialOperator::CovariantDerivative) {
      return detail::GradientBasis(
        stored, detail::LeafGeometry(*bound_).GetCoordinateSystem());
    }
    throw pcms_error(std::string("PointEvaluator::OutputBasis: ") +
                     std::string(ToString(op_)) + " is not implemented");
  }

  /// @brief Writes the field's values at the BoundPoints's FoundPoints() in
  ///        NativeBasis of the field's basis.
  /// @param field field to evaluate; its output shape and basis are checked
  /// @param values output view; rows of other points may be left unset
  virtual void EvaluateImpl(
    const Field<T>& field,
    ValueView<T, DeviceMemorySpace, LayoutPolicy> values) const = 0;

  /// @brief functional = E^T values + beta functional, on the owned DOF
  ///        holders; beta == 0 must not read the functional.
  ///        Called only if SupportsTranspose(), with checked arguments and
  ///        values in the basis EvaluateImpl writes.
  virtual void EvaluateTransposeImpl(
    Rank2View<const T, DeviceMemorySpace, LayoutPolicy> /*values*/,
    Field<T>& /*functional*/, T /*beta*/) const
  {
  }

private:
  template <typename U, typename L>
  friend void detail::EvaluateTranspose(
    const PointEvaluator<U, L>& evaluator,
    ValueView<const U, DeviceMemorySpace, L> values, Field<U>& functional,
    U beta);
  template <typename U, typename L>
  friend bool detail::ConvertsValues(const PointEvaluator<U, L>& evaluator);

  // detail::ConvertsValues: the bases of the geometry's system whose values
  // fill the accepted layout (any layout: of one value)
  [[nodiscard]] bool ConvertsValues() const
  {
    const auto& system = detail::LeafGeometry(*bound_).GetCoordinateSystem();
    const int dim = system->Dimension();
    const int components =
      accepted_layout_ != nullptr ? accepted_layout_->GetNumComponents() : dim;
    std::vector<ValueBasis> bases{ValueBasis{}};
    for (const auto scaling :
         {ComponentScaling::Natural, ComponentScaling::Physical}) {
      if (components == dim) {
        bases.push_back(ValueBasis{system, scaling, values::Vector});
        bases.push_back(ValueBasis{system, scaling, values::Covector});
      }
      if (components == dim * dim) {
        bases.push_back(ValueBasis{system, scaling, values::Tensor});
      }
    }
    for (const auto& stored : bases) {
      try {
        if (!Identity(detail::PlanConversion(*bound_, NativeBasis(stored),
                                             OutputBasis(stored)))) {
          return true;
        }
      } catch (const pcms_error&) {
        // values Evaluate does not write
        continue;
      }
    }
    return false;
  }

  // whether values of T in this layout are re-expressed between bases
  static constexpr bool Converts =
    std::is_same_v<T, Real> &&
    std::is_same_v<LayoutPolicy, detail::default_layout_for_memory_space_t<
                                   DeviceMemorySpace>>;

  static bool Identity(const std::vector<detail::ValueConversion>& plans)
  {
    return std::ranges::all_of(
      plans, [](const auto& plan) { return plan.Identity(); });
  }

  // whether values in the basis EvaluateImpl writes are converted to `basis`
  [[nodiscard]] bool Conversion(const char* caller, const ValueBasis& native,
                                const ValueBasis& basis) const
  {
    const bool convert =
      !Identity(detail::PlanConversion(*bound_, native, basis));
    if (!Converts && convert) {
      throw pcms_error(std::string(caller) +
                       ": re-expressing values in another basis requires "
                       "T == Real");
    }
    return convert;
  }

  // Evaluate or EvaluateInBasis into `values`, in the basis it is tagged with
  void EvaluateIn(const char* caller, const Field<T>& field,
                  ValueView<T, DeviceMemorySpace, LayoutPolicy> values) const
  {
    const ValueBasis native = NativeBasis(field.GetData().GetValueBasis());
    const bool convert = Conversion(caller, native, values.GetBasis());
    CheckArguments(caller, field, values.GetValues(), values.GetBasis());
    const auto out = values.GetValues();
    if (!convert) {
      EvaluateImpl(field,
                   ValueView<T, DeviceMemorySpace, LayoutPolicy>(native, out));
    } else if constexpr (Converts) {
      // the values EvaluateImpl writes in `values` itself when they have its
      // components
      const auto columns = NativeColumns(native, values.GetBasis(), out);
      const auto in =
        columns == out.extent(1) ? out : Buffer(out.extent(0), columns);
      EvaluateImpl(field, ValueView<Real, DeviceMemorySpace>(native, in));
      detail::ConvertValues(
        *bound_,
        ValueView<const Real, DeviceMemorySpace>(
          native, Rank2View<const Real, DeviceMemorySpace>(in)),
        values);
    }
    const auto filled = FilledPoints();
    if (filled.extent(0) > 0) {
      detail::FillRows(out, filled,
                       static_cast<T>(bound_->Policy().fill_value));
    }
  }

  void TransposeChecked(
    const char* caller,
    ValueView<const T, DeviceMemorySpace, LayoutPolicy> values,
    Field<T>& functional, T beta, bool strict) const
  {
    if (!SupportsTranspose() || op_ != DifferentialOperator::Value) {
      throw pcms_error(std::string(caller) + ": not supported");
    }
    const ValueBasis& stored = functional.GetData().GetValueBasis();
    const ValueBasis native = NativeBasis(stored);
    const ValueBasis basis = strict ? OutputBasis(stored) : values.GetBasis();
    if (strict) {
      detail::CheckWrittenValueBasis(caller, values.GetBasis(), basis);
    }
    const bool convert = Conversion(caller, native, basis);
    CheckArguments(caller, functional, values.GetValues(), basis);
    // the rows this evaluator fills load no DOFs
    auto rows = values.GetValues();
    Kokkos::View<T**, DeviceMemorySpace> masked;
    if constexpr (std::is_same_v<LayoutPolicy,
                                 detail::default_layout_for_memory_space_t<
                                   DeviceMemorySpace>>) {
      if (const auto filled = FilledPoints(); filled.extent(0) > 0) {
        masked = Kokkos::View<T**, DeviceMemorySpace>(
          Kokkos::view_alloc(Kokkos::WithoutInitializing, "transpose_masked"),
          rows.extent(0), rows.extent(1));
        detail::CopyDeviceRank2ViewToDeviceView(masked, rows);
        detail::FillRows(MakeRank2View(masked), filled, T{0});
        rows = MakeConstRank2View(masked);
      }
    }
    if (!convert) {
      EvaluateTransposeImpl(rows, functional, beta);
    } else if constexpr (Converts) {
      const auto in =
        Buffer(rows.extent(0), NativeColumns(native, basis, rows));
      // the conversion writes the found rows only
      detail::FillRows(in, bound_->MissingPoints(), Real{0});
      detail::ConvertValuesTranspose(
        *bound_, ValueView<const Real, DeviceMemorySpace>(basis, rows),
        ValueView<Real, DeviceMemorySpace>(native, in));
      EvaluateTransposeImpl(Rank2View<const Real, DeviceMemorySpace>(in),
                            functional, beta);
    }
  }

  /// @brief Checks that `field` is of the accepted layout and that `values`
  ///        has the shape of the output for it in `basis`.
  /// @throws pcms_error if the layout differs
  /// @throws std::invalid_argument if the shape differs
  template <typename Values>
  void CheckArguments(const char* caller, const Field<T>& field,
                      const Values& values, const ValueBasis& basis) const
  {
    if (accepted_layout_ != nullptr &&
        &field.GetLayout() != accepted_layout_.get()) {
      throw pcms_error(std::string(caller) +
                       ": the field is not a field of the function space "
                       "this evaluator was created from");
    }
    const auto num_points = static_cast<size_t>(NumPoints());
    const auto num_components = static_cast<size_t>(field.NumValues()) *
                                static_cast<size_t>(basis.ComponentsPerValue());
    if (values.extent(0) != num_points || values.extent(1) != num_components) {
      throw std::invalid_argument(
        std::string(caller) + ": the output view is shaped [" +
        std::to_string(values.extent(0)) + "][" +
        std::to_string(values.extent(1)) + "] but must be [" +
        std::to_string(num_points) + "][" + std::to_string(num_components) +
        "] (query points x output components)");
    }
  }

  // the columns of the values in `native` when those in `basis` are `values`
  template <typename Values>
  static std::size_t NativeColumns(const ValueBasis& native,
                                   const ValueBasis& basis,
                                   const Values& values)
  {
    return values.extent(1) /
           static_cast<std::size_t>(basis.ComponentsPerValue()) *
           static_cast<std::size_t>(native.ComponentsPerValue());
  }

  // [rows][columns] storage of the values EvaluateImpl writes when they are
  // re-expressed in another number of components, reused across calls
  Rank2View<Real, DeviceMemorySpace> Buffer(std::size_t rows,
                                            std::size_t columns) const
  {
    detail::ReserveRows(buffer_, "point_evaluator_buffer", rows * columns);
    return Rank2View<Real, DeviceMemorySpace>(buffer_.data(), rows, columns);
  }

  std::shared_ptr<const BoundPoints> bound_;
  DifferentialOperator op_;
  // layout of the fields Evaluate accepts; null accepts any field
  std::shared_ptr<const FieldLayout> accepted_layout_;
  mutable Kokkos::View<Real*, DeviceMemorySpace> buffer_;
};

template <typename T, typename LayoutPolicy>
bool detail::ConvertsValues(const PointEvaluator<T, LayoutPolicy>& evaluator)
{
  return evaluator.ConvertsValues();
}

template <typename T, typename LayoutPolicy>
void detail::EvaluateTranspose(
  const PointEvaluator<T, LayoutPolicy>& evaluator,
  ValueView<const T, DeviceMemorySpace, LayoutPolicy> values,
  Field<T>& functional, T beta)
{
  evaluator.TransposeChecked("PointEvaluator::EvaluateTranspose", values,
                             functional, beta, false);
}

// Variant types using default layout for device memory space
using PointEvaluatorVariant =
  std::variant<std::unique_ptr<PointEvaluator<int8_t>>,
               std::unique_ptr<PointEvaluator<int32_t>>,
               std::unique_ptr<PointEvaluator<int64_t>>,
               std::unique_ptr<PointEvaluator<float>>,
               std::unique_ptr<PointEvaluator<double>>>;

} // namespace pcms

#endif // PCMS_FIELD_POINT_EVALUATOR_HPP
