#ifndef PCMS_TRANSFER_L2_INNER_PRODUCT_HPP
#define PCMS_TRANSFER_L2_INNER_PRODUCT_HPP

#include "pcms/field/detail/analytic_like.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/geometry/quadrature.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <memory>
#include <optional>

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
  /// @param quadrature a quadrature of the space's geometry in place of the
  ///        space's own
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

/// @return the 2-norm of the differences of the moments (integral of u m)
///         of the source and the target over the monomials m of degree at
///         most `degree` in the coordinates of their coordinate system (1, R,
///         theta, Z for degree 1 in cylindrical (R, theta, Z)), each integral
///         by its function space's quadrature, over all components. Collective
///         over the ranks of each geometry.
/// @throws pcms_error if the coordinate systems or the numbers of components
///         differ, `degree` is not 0, 1 or 2, or a space has no quadrature
[[nodiscard]] Real MomentError(const Function<Real>& source,
                               const Function<Real>& target, int degree = 1);

} // namespace pcms

#endif // PCMS_TRANSFER_L2_INNER_PRODUCT_HPP
