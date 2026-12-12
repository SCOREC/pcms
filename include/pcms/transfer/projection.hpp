#ifndef PCMS_TRANSFER_PROJECTION_HPP
#define PCMS_TRANSFER_PROJECTION_HPP

#include "pcms/field/detail/analytic_like.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/out_of_bounds_policy.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/geometry/quadrature.hpp"
#include "pcms/transfer/mass_matrix_type.hpp"
#include "pcms/transfer/transfer_operator.hpp"
#include "pcms/utility/types.hpp"

#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <variant>

namespace pcms
{

/// @brief No control variate.
struct NoControlVariate
{};

/// @brief The cross-fitted control variate: the samples of fold k take the
///        residual from g_-k, a fit of the samples outside fold k, and the
///        projection adds the mean of the g_-k.
struct CrossFit
{
  int folds = 5;
  /// the seed of the fold of each sample
  std::uint64_t seed = DefaultQuadratureSeed;
  /// -1: g_-k = E^T W_-k f / E^T W_-k 1 (Shepard); else the moving least
  /// squares fit of this degree
  int mls_degree = -1;
};

/// @brief The control variate g of a projection, subtracted from the source
///        before integrating and added back after the solve: none, an
///        operator C from the source onto the target space (g = C u), or a
///        cross fit of the samples.
using ControlVariate =
  std::variant<NoControlVariate, std::shared_ptr<const TransferOperator<Real>>,
               CrossFit>;

/// @brief How the mass system of a projection is solved.
struct LinearSolveOptions
{
  /// @brief Solution method
  enum class Method
  {
    /// Assembled when PCMS has PETSc, the layout is on one rank, the mass
    /// integration is polynomial-exact and the evaluator has evaluation rows;
    /// MatrixFree otherwise
    Automatic,
    /// Conjugate gradients preconditioned by the lumped mass, matrix free
    MatrixFree,
    /// PETSc KSP on the assembled matrix (conjugate gradients preconditioned
    /// by its diagonal, unless the PETSc options say otherwise); needs
    /// PCMS_ENABLE_PETSC and a polynomial-exact mass integration
    Assembled
  };
  /// Solution method
  Method method = Method::Automatic;
  /// Relative residual tolerance
  Real relative_tolerance = 1e-12;
  /// Iteration limit; 0 means the number of unknowns
  int max_iterations = 0;
  /// Assembled: PETSc options prefix of the KSP
  std::string petsc_options_prefix;
};

/// @brief The mass matrix of a projection.
struct MassMatrix
{
  /// Consistent: E^T W E; Lumped: its row sums, a diagonal
  MassMatrixType type = MassMatrixType::Consistent;
  /// the rule, on the target's geometry; unset: the target space's own. A
  /// sampled rule gives 0 on the basis functions without a point in their
  /// support (the pseudo-inverse); with the right-hand side's MonteCarlo,
  /// its points.
  std::optional<Integration> integration;
  LinearSolveOptions solve;
};

/// @brief The choices of a projection.
struct ProjectionOptions
{
  /// the rule of the right-hand side, on the target's geometry; Gauss order
  /// -1: max(2, s + t) for source and target degrees s and t, max(2, 2 t + 2)
  /// if the source reproduces no polynomials (an analytic function), 2 if
  /// the target reproduces none; at most the highest the geometry has
  Integration integration = Gauss{};
  /// unset: for a sampled integration (Quadrature::degree < 0), the
  /// interpolation of the source onto a nodal target, or else its projection
  /// with the target's own rule; none otherwise
  std::optional<ControlVariate> control_variate;
  MassMatrix mass;
  /// the out-of-bounds policy of the source's evaluation
  OutOfBoundsPolicy policy;
};

/// @brief Galerkin L2 projection of any evaluable source onto target_space,
///        x = h + M^-1 E^T W (f - c): E is the target space at the points of
///        the integration, W their weights, f the source there, and (h, c)
///        the control variate and its values at the points. Fields of several
///        components are projected componentwise, without the metric. The
///        source is evaluated at the target's points in the target's
///        coordinate system. The operator holds `source` and `target_space`.
///        A lumped projection without a control variate whose integration is
///        exact for the product of the source and the target (Intersection,
///        or Gauss on the source's geometry) on the source's domain
///        preserves Moments{0}, and is bounded for nonnegative nodal bases
///        and weights.
/// @throws pcms_error if `source` or `target_space` is null, the source has
///         no geometry, the target space's evaluator does not support the
///         transpose or the space has no quadrature, a rule cannot be made on
///         the target's geometry, a cross fit has a polynomial-exact
///         integration or fewer than 2 folds, a cross fit by moving least
///         squares has a target that is not scalar or is partitioned over
///         several ranks, a control-variate operator is not from the
///         source onto the target space, or the Assembled solve is asked for
///         without PCMS_ENABLE_PETSC
std::unique_ptr<TransferOperator<Real>> CreateProjection(
  std::shared_ptr<const PointEvaluatorFactory> source,
  std::shared_ptr<const FunctionSpace> target_space,
  ProjectionOptions options = {});

/// @brief Projects `source` onto `target`'s space with its moments of the
///        target's order, as CreateConstrained(CreateProjection(source's
///        space, target's space), {Moments{}})->Apply does; a source space
///        without a quadrature integrates them by Gauss{} on the target's
///        geometry. A convenience for a one-off transfer: build the operator
///        once for repeated use.
/// @throws pcms_error as CreateProjection, CreateConstrained and
///         TransferOperator::Apply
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

} // namespace pcms

#endif // PCMS_TRANSFER_PROJECTION_HPP
