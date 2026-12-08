#ifndef PCMS_FIELD_PRESERVE_HPP
#define PCMS_FIELD_PRESERVE_HPP

#include "pcms/field/field.hpp"
#include "pcms/geometry/quadrature.hpp"
#include "pcms/utility/types.hpp"
#include <memory>
#include <optional>
#include <variant>
#include <vector>

namespace pcms
{

/// @brief The moments of a function u: the integrals of u m over the
///        monomials m of degree at most `degree` in the coordinates of the
///        target's coordinate system, centred at the target domain's centroid
///        and scaled by its RMS distance from it, in graded order (1, x, y,
///        x^2, x y, y^2 in two dimensions).
struct Moments
{
  /// -1: the polynomial degree the target space reproduces, or 0 if it
  /// reproduces none
  int degree = -1;
  /// the rule of the source's integrals, on the target's geometry; unset: the
  /// source space's own
  std::optional<Integration> source_integration;
};

/// @brief The integrals of u . q over functions q of the target space.
struct PreservedFunctions
{
  std::vector<std::shared_ptr<const Function<Real>>> functions;
  /// the rule of the source's integrals, on the target's geometry; unset: the
  /// source space's own
  std::optional<Integration> source_integration;
};

/// @brief A requirement linear in a transfer's result: its functionals equal
///        the source's.
using LinearConstraint = std::variant<Moments, PreservedFunctions>;

/// @brief How the monomials of Moments enter the integrals.
enum class MomentMonomials
{
  /// interpolated in the target space: the functionals of the target space
  /// a constraint on a transfer into it preserves
  Interpolated,
  /// the monomials themselves
  Exact
};

} // namespace pcms

#endif // PCMS_FIELD_PRESERVE_HPP
