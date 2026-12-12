#ifndef PCMS_TRANSFER_L2_INNER_PRODUCT_HPP
#define PCMS_TRANSFER_L2_INNER_PRODUCT_HPP

#include "pcms/field/detail/analytic_like.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/field/preserve.hpp"
#include "pcms/field/value_array.hpp"
#include "pcms/geometry/quadrature.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <memory>
#include <optional>
#include <vector>

namespace pcms
{

/// @brief Integrals of the fields of a space by quadrature. Vectors and
///        covectors are paired by the metric of their coordinate system. The
///        integrals are over the ranks the quadrature's geometry is
///        partitioned over, and collective over them.
class L2Integral
{
public:
  /// @param space the space of u, whose geometry the quadrature is on
  /// @param other the evaluator source of v (a space, or an operator on one),
  ///        with as many components as `space`; null for `space` itself
  /// @param quadrature a quadrature of the space's geometry; unset: the Gauss
  ///        rule of the degree of the product of u and v, as a projection's
  ///        Gauss{} (exact if both reproduce polynomials, 2 p + 2 for a v that
  ///        does not, such as an analytic function), or the space's own if
  ///        the space reproduces none
  /// @throws pcms_error if no quadrature is given and the space has none, the
  ///         quadrature is not on the space's geometry, or the evaluators
  ///         cannot be created
  explicit L2Integral(std::shared_ptr<const FunctionSpace> space,
                      std::shared_ptr<const PointEvaluatorFactory> other = {},
                      std::optional<Quadrature> quadrature = {});
  ~L2Integral();

  /// @return the integral of a scalar field
  /// @throws pcms_error for a field of several components
  [[nodiscard]] Real Apply(const Field<Real>& u) const;

  /// @return the integral of u . v
  [[nodiscard]] Real Inner(const Field<Real>& u, const Field<Real>& v) const;

  /// @return sqrt of the integral of |u - v|^2, from the pointwise difference
  [[nodiscard]] Real NormDifference(const Field<Real>& u,
                                    const Field<Real>& v) const;

  /// @return sqrt of the integral of |u|^2
  [[nodiscard]] Real Norm(const Field<Real>& u) const;

  /// @return |Omega|, the measure of the domain by the quadrature, in the
  ///         physical measure (R dR dtheta dZ in cylindrical coordinates)
  [[nodiscard]] Real Measure() const;

  /// @return sqrt of the integral of |u - v|^2 over |Omega|, the RMS of the
  ///         difference
  [[nodiscard]] Real RMS(const Field<Real>& u, const Field<Real>& v) const;

private:
  class Form;
  std::unique_ptr<const Form> form_;
};

/// @return L2Integral(u's space, v's space).NormDifference(u, v). A
///         convenience for a one-off norm: build the L2Integral once for
///         repeated use.
/// @throws pcms_error as L2Integral
[[nodiscard]] Real L2NormDifference(const Function<Real>& u,
                                    const Function<Real>& v);

/// @return the L2 norm of u - fn for the analytic function `fn`, which takes
///         points in u's coordinate system and writes values in u's value
///         basis
/// @throws pcms_error as AnalyticSpace::CreateFunction and L2Integral
template <typename F>
  requires detail::AnalyticFunctorOf<F, Real>
[[nodiscard]] Real L2NormDifference(const Function<Real>& u, const F& fn)
{
  return L2NormDifference(u, detail::AnalyticLike(fn, u));
}

/// @brief Differences of the moments of two functions.
struct MomentResidualValues
{
  /// [monomial][component], in the value basis of the functions
  ValueArray<Real, HostMemorySpace> residuals;
  /// [monomial][coordinate]: the exponent of each coordinate in each monomial
  Kokkos::View<int**, HostMemorySpace> exponents;
};

/// @return the differences of the moments of the source and the target: the
///         integrals of each component of u times each monomial of
///         `moments`, the source's by its space's quadrature and the target's
///         by its own.
///         Interpolated monomials of a degree the target space does not
///         reproduce are evaluated at the source's quadrature points, which
///         must lie in the target's geometry. Collective over the ranks of
///         each geometry.
/// @throws pcms_error if the coordinate systems, the numbers of components or
///         the value bases of the source and the target differ,
///         `moments.degree` is below -1, a space has no quadrature, or
///         interpolated monomials do not interpolate into the target space
[[nodiscard]] MomentResidualValues MomentResiduals(
  const Function<Real>& source, const Function<Real>& target,
  const Moments& moments = {},
  MomentMonomials monomials = MomentMonomials::Interpolated);

/// @return the 2-norm of MomentResiduals
/// @throws pcms_error as MomentResiduals
[[nodiscard]] Real MomentError(
  const Function<Real>& source, const Function<Real>& target,
  const Moments& moments = {},
  MomentMonomials monomials = MomentMonomials::Interpolated);

} // namespace pcms

#endif // PCMS_TRANSFER_L2_INNER_PRODUCT_HPP
