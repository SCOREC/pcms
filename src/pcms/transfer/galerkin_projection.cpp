#include "pcms/transfer/galerkin_projection.hpp"
#include "pcms/configuration.hpp"
#include "pcms/field/detail/field_ops.hpp"
#include "pcms/transfer/preserved_functionals.hpp"
#ifdef PCMS_ENABLE_OMEGA_H
#include "pcms/transfer/omega_h_intersection_quadrature.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <span>
#include <type_traits>
#include <variant>

namespace pcms::transfer
{

namespace detail
{

int ProductDegree(const PointEvaluatorFactory& source,
                  const FunctionSpace& target)
{
  const int s = source.ReproducedPolynomialDegree();
  const int t = target.ReproducedPolynomialDegree();
  if (t < 0) {
    return -1;
  }
  return std::max(2, s < 0 ? 2 * t + 2 : s + t);
}

Quadrature GaussOfDegree(const FunctionSpace& target, int degree)
{
  const int own = target.HasQuadrature() ? target.GetQuadrature().degree : -1;
  if (target.HasQuadrature() && own >= degree) {
    return target.GetQuadrature();
  }
  for (int d = degree; d > std::max(own, 1); --d) {
    try {
      return CreateGaussQuadrature(target.GetGeometry(), d);
    } catch (const pcms_error&) {
      continue; // the geometry has no rule of this degree
    }
  }
  return target.HasQuadrature()
           ? target.GetQuadrature()
           : CreateGaussQuadrature(target.GetGeometry(), std::max(own, 1));
}

Quadrature MakeQuadrature(const Integration& integration,
                          const PointEvaluatorFactory& source,
                          const FunctionSpace& target)
{
  const auto& geometry = target.GetGeometry();
  const int product = ProductDegree(source, target);
  const int degree = product < 0 ? 2 : product;
  return std::visit(
    [&](const auto& rule) -> Quadrature {
      using Rule = std::decay_t<decltype(rule)>;
      if constexpr (std::is_same_v<Rule, Gauss>) {
        if (rule.order >= 0) {
          return CreateGaussQuadrature(geometry, rule.order);
        }
        return GaussOfDegree(target, degree);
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

} // namespace detail

namespace
{

ControlVariateOptions ResolveControlVariate(
  const std::optional<ControlVariate>& control_variate)
{
  if (!control_variate) {
    return {};
  }
  return std::visit(
    [](const auto& value) -> ControlVariateOptions {
      if constexpr (std::is_same_v<std::decay_t<decltype(value)>,
                                   ControlVariateOptions>) {
        return value;
      } else {
        return {.method = value};
      }
    },
    *control_variate);
}

// the quadrature of the mass matrix: the right-hand side's for the same rule
std::optional<Quadrature> MassQuadrature(const ProjectionOptions& options,
                                         const Quadrature& right_hand_side,
                                         const FunctionSpace& target)
{
  if (!options.mass.integration) {
    return std::nullopt;
  }
  if (detail::SameRule(*options.mass.integration, options.integration)) {
    return right_hand_side;
  }
  return detail::MakeQuadrature(*options.mass.integration, target, target);
}

// the smallest weight of `quadrature` over the ranks (collective)
Real MinWeight(const Quadrature& quadrature)
{
  const auto weights = quadrature.weights;
  Real min = 0;
  Kokkos::parallel_reduce(
    "pcms::GalerkinProjection::MinWeight",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0,
                                                            weights.extent(0)),
    KOKKOS_LAMBDA(const std::size_t p, Real& m) {
      m = weights(p) < m ? weights(p) : m;
    },
    Kokkos::Min<Real>(min));
  Real negated = -min;
  pcms::detail::MaxOverRanks(*quadrature.points->GetGeometry(),
                             std::span<Real>(&negated, 1));
  return -negated;
}

// Moments{0} and the bounds for a lumped projection without a control
// variate whose right-hand side is exact for the product of the source and
// the target on the target's domain (collective)
TransferProperties Properties(
  const std::shared_ptr<const PointEvaluatorFactory>& source,
  const std::shared_ptr<const FunctionSpace>& target,
  const ProjectionOptions& options, const Quadrature& right_hand_side,
  bool control_variate)
{
  const int s = source->ReproducedPolynomialDegree();
  const int t = target->ReproducedPolynomialDegree();
  const bool exact =
    s >= 0 && t >= 0 && right_hand_side.degree >= s + t &&
    (std::holds_alternative<Intersection>(options.integration) ||
     source->GetGeometry() == target->GetGeometry());
  if (options.mass.type != MassMatrixType::Lumped || options.mass.integration ||
      control_variate || !exact || !detail::SameDomain(source, target)) {
    return {};
  }
  return {.preserves = {Moments{.degree = 0}},
          .bounded = pcms::detail::NonNegativeNodalBasis(*source) &&
                     pcms::detail::NonNegativeNodalBasis(*target) &&
                     MinWeight(right_hand_side) >= 0};
}

} // namespace

GalerkinProjection::GalerkinProjection(
  std::shared_ptr<const PointEvaluatorFactory> source,
  std::shared_ptr<const FunctionSpace> target_space,
  const ProjectionOptions& options)
  : TransferOperator<Real>(source, target_space),
    right_hand_side_(
      target_space, source,
      detail::FormOptions{.quadrature = detail::MakeQuadrature(
                            options.integration, *source, *target_space),
                          .policy = options.policy}),
    mass_(target_space,
          detail::FormOptions{
            .quadrature = MassQuadrature(
              options, right_hand_side_.GetQuadrature(), *target_space)}),
    functional_(target_space->CreateFunction<Real>()),
    coefficients_(target_space->CreateFunction<Real>()),
    correction_(target_space->CreateFunction<Real>())
{
  detail::RequireCoefficientOperations(target_space, "GalerkinProjection");
  if (!mass_.TestEvaluator().SupportsTranspose()) {
    throw pcms_error("GalerkinProjection: the target space's evaluator does "
                     "not support the transpose");
  }
  solver_ =
    detail::CreateLinearSolver(mass_, options.mass.type, options.mass.solve);
  auto [method, scale] = ResolveControlVariate(options.control_variate);
  if (!std::isfinite(scale)) {
    throw pcms_error(
      "CreateProjection: the control variate scale must be finite");
  }
  control_scale_ = scale;
  if (scale == 0) {
    method = NoControlVariate{};
  }
  if (const auto* given =
        method
          ? std::get_if<std::shared_ptr<const TransferOperator<Real>>>(&*method)
          : nullptr) {
    if (*given == nullptr || (*given)->GetSource() != source ||
        (*given)->GetTargetSpace() != target_space) {
      throw pcms_error("CreateProjection: the control variate must be an "
                       "operator from the source onto the target space");
    }
    control_ = *given;
  } else if (const auto* cross_fit =
               method ? std::get_if<CrossFit>(&*method) : nullptr) {
    cross_fit_ = std::make_unique<detail::CrossFitControlVariate>(
      right_hand_side_, *cross_fit);
  } else if (!method && right_hand_side_.GetQuadrature().degree < 0) {
    if (target_space->HasNodalDOFs()) {
      control_ = std::make_shared<pcms::detail::Interpolator<Real>>(
        source, target_space, options.policy);
    } else {
      control_ = std::make_shared<GalerkinProjection>(
        source, target_space,
        ProjectionOptions{.integration = target_space->GetQuadrature(),
                          .control_variate = NoControlVariate{},
                          .mass = options.mass,
                          .policy = options.policy});
    }
  }
  if (control_ != nullptr) {
    control_variate_.emplace(right_hand_side_.WithTrial(target_space));
  }
  SetProperties(Properties(source, target_space, options,
                           right_hand_side_.GetQuadrature(),
                           control_ != nullptr || cross_fit_ != nullptr));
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
    // Take the residual at the quadrature points before assembling it.
    auto& control = InBasis(coefficients_, basis);
    control_->Apply(source, control);
    right_hand_side_.ApplyDifference(source, *control_variate_, control,
                                     functional, control_scale_);
  } else if (cross_fit_) {
    cross_fit_->Apply(source, functional, InBasis(coefficients_, basis),
                      control_scale_);
  } else {
    right_hand_side_.Apply(source, functional);
  }
  solver_->Solve(functional, target);
  if (control_variate_ || cross_fit_) {
    pcms::detail::LinearSum(control_scale_, coefficients_, Real(1), target,
                            target);
  }
}

bool GalerkinProjection::SupportsTranspose() const noexcept
{
  return cross_fit_ == nullptr &&
         right_hand_side_.TrialEvaluator().SupportsTranspose() &&
         (control_ == nullptr || control_->SupportsTranspose());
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
  // z = M^-1 v
  auto& z = InBasis(coefficients_, basis);
  solver_->Solve(source, z);
  right_hand_side_.ApplyTranspose(z, target, beta);
  if (control_variate_) {
    // + alpha C^T (v - B_VV z)
    auto& residual = InBasis(functional_, basis);
    auto& correction = InBasis(correction_, basis);
    control_variate_->Apply(z, correction);
    pcms::detail::LinearSum(control_scale_, source, -control_scale_, correction,
                            residual);
    pcms::detail::ApplyTranspose(*control_, residual, target, Real(1));
  }
}

} // namespace pcms::transfer
