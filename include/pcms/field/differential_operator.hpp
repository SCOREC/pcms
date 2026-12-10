#ifndef PCMS_FIELD_DIFFERENTIAL_OPERATOR_HPP
#define PCMS_FIELD_DIFFERENTIAL_OPERATOR_HPP

#include <string_view>

namespace pcms
{

/// @brief The quantity a point evaluator computes from a field.
enum class DifferentialOperator
{
  /// the field's values
  Value,
  /// ∇v: one covariant index appended; a tensor
  CovariantDerivative,
  /// ∇∇v: two covariant indices appended; a tensor
  SecondCovariantDerivative,
  /// partial derivatives of the components along the coordinates;
  /// ValueKind::Components
  PartialDerivative,
  /// second partial derivatives of the components along the coordinates;
  /// ValueKind::Components
  SecondPartialDerivative,
  /// contraction of the covariant derivative: one index removed
  Divergence,
  /// antisymmetric part of the covariant derivative; rank preserved; odd
  /// parity
  Curl
};

[[nodiscard]] constexpr std::string_view ToString(
  DifferentialOperator op) noexcept
{
  switch (op) {
    case DifferentialOperator::Value: return "Value";
    case DifferentialOperator::CovariantDerivative:
      return "CovariantDerivative";
    case DifferentialOperator::SecondCovariantDerivative:
      return "SecondCovariantDerivative";
    case DifferentialOperator::PartialDerivative: return "PartialDerivative";
    case DifferentialOperator::SecondPartialDerivative:
      return "SecondPartialDerivative";
    case DifferentialOperator::Divergence: return "Divergence";
    case DifferentialOperator::Curl: return "Curl";
  }
  return "?";
}

} // namespace pcms

#endif // PCMS_FIELD_DIFFERENTIAL_OPERATOR_HPP
