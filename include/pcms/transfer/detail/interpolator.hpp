#ifndef PCMS_TRANSFER_DETAIL_INTERPOLATOR_HPP
#define PCMS_TRANSFER_DETAIL_INTERPOLATOR_HPP

#include "pcms/field/field.hpp"
#include "pcms/field/detail/field_ops.hpp"
#include "pcms/field/field_data.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/field/out_of_bounds_policy.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/transfer/transfer_operator.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/detail/profile.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <memory>
#include <string>

namespace pcms::detail
{

/// @return `target_space`, an interpolator's target
/// @throws pcms_error if `target_space` has no nodal DOFs
std::shared_ptr<const FunctionSpace> RequireNodalTarget(
  std::shared_ptr<const FunctionSpace> target_space);

// Interpolator<T> separates the expensive localization step from the cheap
// repeated evaluation step, making it efficient to use in a coupling loop.
// Create it with CreateInterpolator (pcms/transfer/interpolator.hpp).
//
// Construct once per source×target function-space pair (localizes target DOF
// coordinates into the source mesh), then call Apply repeatedly for different
// field states at zero additional localization cost. Any Field sharing the
// same target FunctionSpace can be passed to Apply.
template <typename T>
class Interpolator : public TransferOperator<T>
{
public:
  // Expensive: localizes target DOF coords into source mesh. Called once.
  /// @param source factory evaluated at the target's DOF-holder coordinates
  /// @param target_space space whose DOF holders receive the values
  /// @param policy out-of-bounds policy for the evaluation
  /// @throws pcms_error if the source or the target space is null, the source
  ///         has no geometry, or the target's DOFs are not values at its DOF
  ///         holders
  Interpolator(std::shared_ptr<const PointEvaluatorFactory> source,
               std::shared_ptr<const FunctionSpace> target_space,
               OutOfBoundsPolicy policy = {})
    : source_(Require(std::move(source), "source")),
      target_space_(
        RequireNodalTarget(Require(std::move(target_space), "target space"))),
      num_points_(static_cast<LO>(target_space_->GetLayout()
                                    ->GetDOFHolderCoordinates()
                                    .GetValues()
                                    .extent(0))),
      n_comp_(target_space_->GetLayout()->GetNumComponents()),
      evaluator_(source_->CreatePointEvaluator<T>(
        BindTargetSites(*source_, *target_space_, policy))),
      target_values_("interp_output", num_points_, n_comp_)
  {
  }

  [[nodiscard]] bool SupportsTranspose() const noexcept override
  {
    return evaluator_->SupportsTranspose();
  }

private:
  void ApplyImpl(const Field<T>& source, Field<T>& target) const override
  {
    PCMS_FUNCTION_TIMER;
    evaluator_->EvaluateInBasis(
      source, ValueView<T, DeviceMemorySpace>(target.GetData().GetValueBasis(),
                                              MakeRank2View(target_values_)));
    target.SetDOFHolderDataUnchecked(MakeConstRank2View(target_values_));
    target.Synchronize();
  }

  /// The source evaluator's EvaluateTranspose: `source` holds data at the
  /// target's DOF holders (loads), `target` is a functional of the source
  /// space's layout. The totals of the loads are preserved when the
  /// interpolation reproduces constants.
  void ApplyTransposeImpl(const Field<T>& source, Field<T>& target,
                          T beta) const override
  {
    PCMS_FUNCTION_TIMER;
    if (&source.GetLayout() != target_space_->GetLayout().get()) {
      throw pcms_error("Interpolator::ApplyTranspose: the source must be a "
                       "field of the target space's layout");
    }
    EvaluateTranspose(*evaluator_, source.GetDOFHolderData(), target, beta);
  }

  template <typename P>
  static P Require(P p, const char* what)
  {
    if (p == nullptr) {
      throw pcms_error(std::string("Interpolator: the ") + what +
                       " must not be null");
    }
    return p;
  }

  static std::shared_ptr<const BoundPoints> BindTargetSites(
    const PointEvaluatorFactory& source, const FunctionSpace& target_space,
    OutOfBoundsPolicy policy)
  {
    const auto geometry = source.GetGeometry();
    if (geometry == nullptr) {
      throw pcms_error("Interpolator: the source has no geometry");
    }
    const auto& layout = *target_space.GetLayout();
    // a space on the source's geometry: its holders in the geometry's own
    // parameters, without a search
    return geometry->Bind(geometry == target_space.GetGeometry()
                            ? layout.GetDOFHolderCoordinates()
                            : target_space.GetDOFHolderCoordinates(),
                          DOFHolderOwners(layout), policy);
  }

  std::shared_ptr<const PointEvaluatorFactory> source_;
  std::shared_ptr<const FunctionSpace> target_space_;
  LO num_points_;
  int n_comp_;
  std::unique_ptr<PointEvaluator<T>> evaluator_;
  mutable Kokkos::View<T**, DeviceMemorySpace> target_values_;
};

} // namespace pcms::detail

#endif // PCMS_TRANSFER_DETAIL_INTERPOLATOR_HPP
