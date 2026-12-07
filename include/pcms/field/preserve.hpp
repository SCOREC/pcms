#ifndef PCMS_FIELD_PRESERVE_HPP
#define PCMS_FIELD_PRESERVE_HPP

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
};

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
