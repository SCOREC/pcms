#ifndef PCMS_TRANSFER_PROJECTION_HPP
#define PCMS_TRANSFER_PROJECTION_HPP

// Factories for the Galerkin projections. They are always built;
// CreateConservativeProjection throws pcms_error in a build without
// PCMS_ENABLE_OMEGA_H.

#include "pcms/field/detail/analytic_like.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/geometry/quadrature.hpp"
#include "pcms/transfer/mass_matrix_type.hpp"
#include "pcms/transfer/transfer_operator.hpp"
#include "pcms/utility/types.hpp"

#include <cstdint>
#include <memory>

namespace pcms
{

/// Galerkin L2 projection of any evaluable source onto target_space: solves
/// the mass system M x = b with b = E^T W f, where E evaluates the target
/// space at the points of a quadrature, W holds its weights and f is the
/// source at the points. The right-hand side uses the target space's natural
/// quadrature if its degree is at least max(2, source degree + target degree)
/// (ReproducedPolynomialDegree; 2 if either is unknown), otherwise a Gauss rule
/// of that degree on the target space's geometry; the mass matrix uses the
/// natural quadrature. A field with several
/// components is projected jointly (the components do not couple): the
/// components of a vector or covector are projected one by one in their
/// coordinate system, without its metric, which is the L2 projection of
/// L2Integral only where the metric is the identity. The source
/// is evaluated at the target's points in the target's coordinate system: a
/// source in another frame needs a target geometry embedded in that frame.
/// The operator holds `source` and `target_space`.
/// @throws pcms_error if `source` or `target_space` is null, the source has no
///         geometry, the target space's evaluator does not support the
///         transpose or has no natural quadrature, or the target geometry has
///         no Gauss rule of the degree needed (Omega_h: degrees 1 and 2, so a
///         P2 source onto a P1 target, which needs 3, throws)
std::unique_ptr<TransferOperator<Real>> CreateProjection(
  std::shared_ptr<const PointEvaluatorFactory> source,
  std::shared_ptr<const FunctionSpace> target_space);

/// @brief Projects `source` onto `target`'s space, as CreateProjection(source's
///        space, target's space)->Apply does. A convenience for a one-off
///        transfer: build the operator once with CreateProjection for
///        repeated use.
/// @throws pcms_error as CreateProjection and TransferOperator::Apply
void Project(const Function<Real>& source, Function<Real>& target);

/// @brief Projects the analytic function `fn` onto `target`'s space. fn takes
///        points in `target`'s coordinate system and writes values in its
///        value basis.
/// @throws pcms_error as AnalyticSpace::CreateFunction and Project
template <typename F>
  requires detail::AnalyticFunctorOf<F, Real>
void Project(const F& fn, Function<Real>& target)
{
  Project(detail::AnalyticLike(fn, target), target);
}

struct ConservativeProjectionOptions
{
  MassMatrixType mass_matrix_type = MassMatrixType::Consistent;
};

/// Conservative (Galerkin L2) projection from source_space to target_space
/// using exact mesh intersection. Both spaces must be scalar Lagrange spaces
/// on Omega_h discretizations. The operator holds both spaces.
/// @throws pcms_error if a space is null, if the spaces are on different
///         meshes and one is partitioned over several ranks (not supported
///         yet), or in a build without PCMS_ENABLE_OMEGA_H
std::unique_ptr<TransferOperator<Real>> CreateConservativeProjection(
  std::shared_ptr<const FunctionSpace> source_space,
  std::shared_ptr<const FunctionSpace> target_space,
  ConservativeProjectionOptions options = {});

struct ControlVariateProjectionOptions
{
  int samples_per_element = 1;
  std::uint64_t seed = DefaultQuadratureSeed;
  MassMatrixType mass_matrix_type = MassMatrixType::Consistent;
};

/// Galerkin projection of any evaluable source onto target_space, with the
/// right-hand side estimated by Monte Carlo sampling with a control variate.
/// target_space must be a scalar Lagrange space on an Omega_h
/// discretization. The operator holds `source` and `target_space`.
/// @throws pcms_error if `source` or `target_space` is null
std::unique_ptr<TransferOperator<Real>> CreateControlVariateProjection(
  std::shared_ptr<const PointEvaluatorFactory> source,
  std::shared_ptr<const FunctionSpace> target_space,
  ControlVariateProjectionOptions options = {});

} // namespace pcms

#endif // PCMS_TRANSFER_PROJECTION_HPP
