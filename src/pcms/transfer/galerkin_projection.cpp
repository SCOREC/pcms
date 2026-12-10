#include "pcms/transfer/galerkin_projection.hpp"
#include "pcms/configuration.hpp"
#include "pcms/field/detail/field_ops.hpp"
#include "pcms/transfer/moments.hpp"
#include "pcms/utility/detail/coordinate_system.hpp"
#ifdef PCMS_ENABLE_OMEGA_H
#include "pcms/transfer/omega_h_intersection_quadrature.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <type_traits>
#include <variant>
#include <vector>

namespace pcms::transfer
{

namespace
{

// the quadrature of `integration` on the target's geometry; Gauss order -1:
// the target's own rule if it has the degree of the product of the source and
// the target, else the Gauss rule of that degree
Quadrature MakeQuadrature(const Integration& integration,
                          const PointEvaluatorFactory& source,
                          const FunctionSpace& target)
{
  const auto& geometry = target.GetGeometry();
  const int s = source.ReproducedPolynomialDegree();
  const int t = target.ReproducedPolynomialDegree();
  const int degree = s < 0 || t < 0 ? 2 : std::max(2, s + t);
  return std::visit(
    [&](const auto& rule) -> Quadrature {
      using Rule = std::decay_t<decltype(rule)>;
      if constexpr (std::is_same_v<Rule, Gauss>) {
        if (rule.order >= 0) {
          return CreateGaussQuadrature(geometry, rule.order);
        }
        const auto& natural = target.GetQuadrature();
        return natural.degree >= degree
                 ? natural
                 : CreateGaussQuadrature(geometry, degree);
      } else if constexpr (std::is_same_v<Rule, MonteCarlo>) {
        return CreateMonteCarloQuadrature(geometry, rule.samples_per_cell,
                                          rule.seed);
      } else if constexpr (std::is_same_v<Rule, Intersection>) {
#ifdef PCMS_ENABLE_OMEGA_H
        return omega_h::CreateIntersectionQuadrature(source.GetGeometry(),
                                                     geometry, degree);
#else
        throw pcms_error("CreateProjection: the Intersection integration "
                         "needs PCMS_ENABLE_OMEGA_H");
#endif
      } else {
        return rule;
      }
    },
    integration);
}

// whether `a` and `b` give the same quadrature
bool SameRule(const Integration& a, const Integration& b)
{
  return a.index() == b.index() &&
         std::visit(
           [&](const auto& rule) {
             using Rule = std::decay_t<decltype(rule)>;
             if constexpr (std::is_same_v<Rule, Quadrature>) {
               return rule.points == std::get<Quadrature>(b).points;
             } else {
               return rule == std::get<Rule>(b);
             }
           },
           a);
}

// the quadrature of the mass matrix: the right-hand side's for the same rule
std::optional<Quadrature> MassQuadrature(const ProjectionOptions& options,
                                         const Quadrature& right_hand_side,
                                         const FunctionSpace& target)
{
  if (!options.mass.integration) {
    return std::nullopt;
  }
  if (SameRule(*options.mass.integration, options.integration)) {
    return right_hand_side;
  }
  return MakeQuadrature(*options.mass.integration, target, target);
}

// whether `source` is a space with a quadrature of its own in the target's
// coordinate system, on the target's domain: the same measure and centroid
// (collective)
bool PreservesByDefault(
  const std::shared_ptr<const PointEvaluatorFactory>& source,
  const std::shared_ptr<const FunctionSpace>& target)
{
  auto space = std::dynamic_pointer_cast<const FunctionSpace>(source);
  if (space == nullptr || !space->HasQuadrature() ||
      !pcms::detail::SameCoordinateSystem(space->GetCoordinateSystem(),
                                          target->GetCoordinateSystem())) {
    return false;
  }
  // a kind may have no rule of the degree its natural quadrature needs
  try {
    (void)space->GetQuadrature();
  } catch (const pcms_error&) {
    return false;
  }
  constexpr Real Tolerance = 1e-10;
  const auto s = detail::DomainMoments(detail::BilinearForm(space));
  const auto t = detail::DomainMoments(detail::BilinearForm(target));
  const Real length =
    std::pow(std::abs(t[0]), 1.0 / static_cast<Real>(t.size() - 1));
  if (!(std::abs(s[0] - t[0]) <= Tolerance * std::abs(t[0]))) {
    return false;
  }
  for (std::size_t d = 1; d < t.size(); ++d) {
    if (!(std::abs(s[d] / s[0] - t[d] / t[0]) <= Tolerance * length)) {
      return false;
    }
  }
  return true;
}

} // namespace

GalerkinProjection::GalerkinProjection(
  std::shared_ptr<const PointEvaluatorFactory> source,
  std::shared_ptr<const FunctionSpace> target_space,
  const ProjectionOptions& options)
  : TransferOperator<Real>(source, target_space),
    right_hand_side_(
      target_space, source,
      detail::FormOptions{.quadrature = MakeQuadrature(options.integration,
                                                       *source, *target_space),
                          .policy = options.policy}),
    mass_(target_space,
          detail::FormOptions{
            .quadrature = MassQuadrature(
              options, right_hand_side_.GetQuadrature(), *target_space)}),
    functional_(target_space->CreateFunction<Real>()),
    coefficients_(target_space->CreateFunction<Real>()),
    correction_(target_space->CreateFunction<Real>()),
    adjusted_(target_space->CreateFunction<Real>())
{
  detail::RequireCoefficientOperations(target_space, "GalerkinProjection");
  if (!mass_.TestEvaluator().SupportsTranspose()) {
    throw pcms_error("GalerkinProjection: the target space's evaluator does "
                     "not support the transpose");
  }
  solver_ =
    detail::CreateLinearSolver(mass_, options.mass.type, options.mass.solve);
  if (const auto* given =
        options.control_variate
          ? std::get_if<std::shared_ptr<const TransferOperator<Real>>>(
              &*options.control_variate)
          : nullptr) {
    if (*given == nullptr || (*given)->GetSource() != source ||
        (*given)->GetTargetSpace() != target_space) {
      throw pcms_error("CreateProjection: the control variate must be an "
                       "operator from the source onto the target space");
    }
    control_ = *given;
  } else if (const auto* cross_fit =
               options.control_variate
                 ? std::get_if<CrossFit>(&*options.control_variate)
                 : nullptr) {
    cross_fit_ = std::make_unique<detail::CrossFitControlVariate>(
      right_hand_side_, *cross_fit);
  } else if (!options.control_variate &&
             right_hand_side_.GetQuadrature().degree < 0) {
    if (target_space->HasNodalDOFs()) {
      control_ = std::make_shared<pcms::detail::Interpolator<Real>>(
        source, target_space, options.policy);
    } else {
      control_ = std::make_shared<GalerkinProjection>(
        source, target_space,
        ProjectionOptions{.integration = target_space->GetQuadrature(),
                          .control_variate = NoControlVariate{},
                          .preserve = std::monostate{},
                          .mass = options.mass,
                          .policy = options.policy});
    }
  }
  if (control_ != nullptr) {
    control_variate_.emplace(right_hand_side_.WithTrial(target_space));
  }
  auto preserve = options.preserve;
  if (!preserve && PreservesByDefault(source, target_space)) {
    preserve = Moments{};
  }
  if (preserve && !std::holds_alternative<std::monostate>(*preserve)) {
    std::optional<Integration> rule;
    if (const auto* moments = std::get_if<Moments>(&*preserve)) {
      rule = moments->source_integration;
    } else {
      rule = std::get<PreservedFunctions>(*preserve).source_integration;
    }
    preserved_ = std::make_unique<detail::PreservedFunctionals>(
      *preserve, source, target_space,
      rule ? std::optional<Quadrature>(
               MakeQuadrature(*rule, *source, *target_space))
           : std::nullopt,
      *solver_, options.policy);
  }
}

Function<Real>& GalerkinProjection::InBasis(Function<Real>& scratch,
                                            const ValueBasis& basis) const
{
  const auto& current = scratch.GetData().GetValueBasis();
  if (current != basis || current.units != basis.units) {
    scratch = GetTargetSpace()->CreateFunction<Real>("", basis);
  }
  return scratch;
}

void GalerkinProjection::ApplyImpl(const Field<Real>& source,
                                   Field<Real>& target) const
{
  const auto& target_space = *GetTargetSpace();
  if (source.GetLayout().GetNumComponents() !=
        target_space.GetLayout()->GetNumComponents() ||
      source.GetData().GetValueType() != target.GetData().GetValueType()) {
    throw pcms_error("GalerkinProjection::Apply: the source and the target "
                     "must have the same value type and number of components");
  }
  if (&target.GetLayout() != target_space.GetLayout().get()) {
    throw pcms_error("GalerkinProjection::Apply: target field layout mismatch");
  }
  ValueBasis basis =
    right_hand_side_.TrialBasis(source.GetData().GetValueBasis());
  basis.units = target.GetData().GetValueBasis().units;
  auto& functional = InBasis(functional_, basis);
  if (control_variate_) {
    // b = E^T W (f - c), the residual taken at the points
    auto& control = InBasis(coefficients_, basis);
    control_->Apply(source, control);
    right_hand_side_.ApplyDifference(source, *control_variate_, control,
                                     functional);
  } else if (cross_fit_) {
    cross_fit_->Apply(source, functional, InBasis(coefficients_, basis));
  } else {
    right_hand_side_.Apply(source, functional);
  }
  solver_->Solve(functional, target);
  if (control_variate_ || cross_fit_) {
    pcms::detail::LinearSum(Real(1), coefficients_, Real(1), target, target);
  }
  if (preserved_) {
    preserved_->Correct(source, target);
  }
}

bool GalerkinProjection::SupportsTranspose() const noexcept
{
  return cross_fit_ == nullptr &&
         right_hand_side_.TrialEvaluator().SupportsTranspose() &&
         (control_ == nullptr || control_->SupportsTranspose()) &&
         (preserved_ == nullptr || preserved_->SupportsTranspose());
}

void GalerkinProjection::ApplyTransposeImpl(const Field<Real>& source,
                                            Field<Real>& target,
                                            Real beta) const
{
  if (!SupportsTranspose()) {
    throw pcms_error("GalerkinProjection::ApplyTranspose: needs a source "
                     "evaluator and a control variate with the transpose, "
                     "and no cross fit");
  }
  if (&source.GetLayout() != GetTargetSpace()->GetLayout().get()) {
    throw pcms_error("GalerkinProjection::ApplyTranspose: the source must be "
                     "a field of the target space's layout");
  }
  const ValueBasis& basis = source.GetData().GetValueBasis();
  // v' = v - A mu
  const Field<Real>* v = &source;
  std::vector<Real> mu;
  if (preserved_) {
    mu = preserved_->Multipliers(source);
    auto& adjusted = InBasis(adjusted_, basis);
    pcms::detail::Scale(Real(1), source, adjusted);
    preserved_->SubtractFunctionals(mu, adjusted);
    v = &adjusted;
  }
  // z = M^-1 v'
  auto& z = InBasis(coefficients_, basis);
  solver_->Solve(*v, z);
  right_hand_side_.ApplyTranspose(z, target, beta);
  if (control_variate_) {
    // + C^T (v' - B_VV z)
    auto& residual = InBasis(functional_, basis);
    auto& correction = InBasis(correction_, basis);
    control_variate_->Apply(z, correction);
    pcms::detail::LinearSum(Real(1), *v, Real(-1), correction, residual);
    pcms::detail::ApplyTranspose(*control_, residual, target, Real(1));
  }
  if (preserved_) {
    // + L^T mu
    preserved_->AddSourceTranspose(mu, basis, target);
  }
}

} // namespace pcms::transfer
