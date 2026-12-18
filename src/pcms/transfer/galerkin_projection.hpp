#ifndef PCMS_TRANSFER_GALERKIN_PROJECTION_HPP
#define PCMS_TRANSFER_GALERKIN_PROJECTION_HPP

#include "pcms/field/field.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/transfer/cross_fit.hpp"
#include "pcms/transfer/forms.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/transfer/linear_solver.hpp"
#include "pcms/transfer/projection.hpp"
#include "pcms/transfer/transfer_operator.hpp"
#include <memory>
#include <optional>

namespace pcms::transfer
{

namespace detail
{

/// @return the degree of a rule for the product of a function of `source`
///         and one of `target`: the sum of the degrees they reproduce, or
///         2 t + 2 if the source reproduces none, at least 2; -1 if the
///         target reproduces none
[[nodiscard]] int ProductDegree(const PointEvaluatorFactory& source,
                                const FunctionSpace& target);

/// @return the target's own rule if it integrates `degree`, else the Gauss
///         rule of `degree` on its geometry, or of the highest degree below
///         it the geometry has, else the target's own rule
/// @throws pcms_error if there is no such rule
[[nodiscard]] Quadrature GaussOfDegree(const FunctionSpace& target, int degree);

/// @return the quadrature of `integration` on the target's geometry; Gauss
///         order -1: GaussOfDegree(ProductDegree), of degree 2 if the target
///         reproduces no polynomials
[[nodiscard]] Quadrature MakeQuadrature(const Integration& integration,
                                        const PointEvaluatorFactory& source,
                                        const FunctionSpace& target);

/// @return whether `a` and `b` give the same quadrature
[[nodiscard]] bool SameRule(const Integration& a, const Integration& b);

} // namespace detail

// Galerkin L2 projection onto a function space V through quadratures:
//   x = M^-1 B_VS u,   M = B(V) on the mass matrix's quadrature,
// with B_VS the form of the source S on the right-hand side's quadrature.
// With a control variate C, only the residual is projected:
//   x = alpha C u + M^-1 E^T W (f - alpha c),
// with f the source and c = (C u) at the right-hand side's points, the
// residual taken there before the one test transpose. A cross fit takes c
// from the folds of the samples (CrossFitControlVariate).
class GalerkinProjection : public TransferOperator<Real>
{
public:
  /// Holds `source` and `target_space`.
  /// @throws pcms_error if the target space's evaluator does not support the
  ///         transpose
  GalerkinProjection(std::shared_ptr<const PointEvaluatorFactory> source,
                     std::shared_ptr<const FunctionSpace> target_space,
                     const ProjectionOptions& options);

  /// Supported when the source's evaluators at the points (and the control
  /// variate) support the transpose:
  /// P^T v = B_VS^T z + alpha C^T (v - B_VV z), z = M^-1 v.
  /// `source` is on the target layout, `target` on the source layout.
  [[nodiscard]] bool SupportsTranspose() const noexcept override;

private:
  void ApplyImpl(const Field<Real>& source, Field<Real>& target) const override;
  void ApplyTransposeImpl(const Field<Real>& source, Field<Real>& target,
                          Real beta) const override;

  /// @return `scratch`, a function of the target space in `basis`
  Function<Real>& InBasis(Function<Real>& scratch,
                          const ValueBasis& basis) const;

  detail::BilinearForm right_hand_side_;
  detail::BilinearForm mass_;
  // the solver of M x = b
  std::unique_ptr<detail::LinearSolver> solver_;
  Real control_scale_ = 1;
  // the control variate: C, and B_VV on the right-hand side's points
  std::shared_ptr<const TransferOperator<Real>> control_;
  std::optional<detail::BilinearForm> control_variate_;
  std::unique_ptr<detail::CrossFitControlVariate> cross_fit_;
  mutable Function<Real> functional_;
  mutable Function<Real> coefficients_;
  mutable Function<Real> correction_;
};

} // namespace pcms::transfer

#endif // PCMS_TRANSFER_GALERKIN_PROJECTION_HPP
