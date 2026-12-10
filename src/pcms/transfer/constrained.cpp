#include "pcms/transfer/constrained.hpp"
#include "pcms/field/detail/field_ops.hpp"
#include "pcms/transfer/preserved_functionals.hpp"
#include "pcms/utility/assert.hpp"
#include <algorithm>
#include <utility>

namespace pcms
{

namespace
{

// whether `held` implies `wanted`: Moments of no higher degree, or the same
// functions, neither with a source_integration
bool Implies(const LinearConstraint& held, const LinearConstraint& wanted,
             int reproduced)
{
  if (held.index() != wanted.index()) {
    return false;
  }
  if (const auto* h = std::get_if<Moments>(&held)) {
    const auto& w = std::get<Moments>(wanted);
    const auto degree = [&](const Moments& m) {
      return m.degree >= 0 ? m.degree : std::max(reproduced, 0);
    };
    return !h->source_integration && !w.source_integration &&
           degree(*h) >= degree(w);
  }
  const auto& h = std::get<PreservedFunctions>(held);
  const auto& w = std::get<PreservedFunctions>(wanted);
  return !h.source_integration && !w.source_integration &&
         h.functions == w.functions;
}

// the transfer followed by the correction onto the constraints
class Constrained final : public TransferOperator<Real>
{
public:
  Constrained(std::shared_ptr<const TransferOperator<Real>> transfer,
              const std::vector<LinearConstraint>& constraints)
    : TransferOperator<Real>(transfer->GetSource(), transfer->GetTargetSpace()),
      transfer_(std::move(transfer)),
      adjusted_(GetTargetSpace()->CreateFunction<Real>())
  {
    const auto& held = transfer_->GetProperties();
    const int reproduced = GetTargetSpace()->ReproducedPolynomialDegree();
    const bool skipped =
      std::ranges::all_of(constraints, [&](const LinearConstraint& wanted) {
        return std::ranges::any_of(held.preserves,
                                   [&](const LinearConstraint& h) {
                                     return Implies(h, wanted, reproduced);
                                   });
      });
    if (skipped) {
      SetProperties(held);
      return;
    }
    preserved_ = std::make_unique<transfer::detail::PreservedFunctionals>(
      constraints, GetSource(), GetTargetSpace());
    TransferProperties properties;
    properties.preserves = constraints;
    SetProperties(std::move(properties));
  }

  [[nodiscard]] bool SupportsTranspose() const noexcept override
  {
    return transfer_->SupportsTranspose() &&
           (preserved_ == nullptr || preserved_->SupportsTranspose());
  }

private:
  void ApplyImpl(const Field<Real>& source, Field<Real>& target) const override
  {
    transfer_->Apply(source, target);
    if (preserved_) {
      preserved_->Correct(source, target);
    }
  }

  // T^T (y - A mu) + L^T mu, mu = G^-T Q^T y
  void ApplyTransposeImpl(const Field<Real>& source, Field<Real>& target,
                          Real beta) const override
  {
    if (preserved_ == nullptr) {
      detail::ApplyTranspose(*transfer_, source, target, beta);
      return;
    }
    if (!SupportsTranspose()) {
      throw pcms_error("CreateConstrained: ApplyTranspose needs a transfer "
                       "and a source evaluation with the transpose");
    }
    if (&source.GetLayout() != GetTargetSpace()->GetLayout().get()) {
      throw pcms_error("CreateConstrained: the source of ApplyTranspose must "
                       "be a field of the target space's layout");
    }
    const ValueBasis& basis = source.GetData().GetValueBasis();
    const auto& current = adjusted_.GetData().GetValueBasis();
    if (current != basis || current.units != basis.units) {
      adjusted_ = GetTargetSpace()->CreateFunction<Real>("", basis);
    }
    const auto mu = preserved_->Multipliers(source);
    detail::Scale(Real(1), source, adjusted_);
    preserved_->SubtractFunctionals(mu, adjusted_);
    detail::ApplyTranspose(*transfer_, adjusted_, target, beta);
    preserved_->AddSourceTranspose(mu, basis, target);
  }

  std::shared_ptr<const TransferOperator<Real>> transfer_;
  std::unique_ptr<transfer::detail::PreservedFunctionals> preserved_;
  mutable Function<Real> adjusted_;
};

} // namespace

std::unique_ptr<TransferOperator<Real>> CreateConstrained(
  std::shared_ptr<const TransferOperator<Real>> transfer,
  std::vector<LinearConstraint> constraints)
{
  if (transfer == nullptr) {
    throw pcms_error("CreateConstrained: the transfer must not be null");
  }
  return std::make_unique<Constrained>(std::move(transfer), constraints);
}

} // namespace pcms
