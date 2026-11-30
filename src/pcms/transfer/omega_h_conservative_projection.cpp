#include "pcms/transfer/omega_h_conservative_projection.hpp"
#include "pcms/transfer/conservative_projection_solver.hpp"
#include "pcms/transfer/omega_h_intersection_rhs_integrator.hpp"
#include "pcms/transfer/omega_h_form_integrator_utils.hpp"
#include "pcms/transfer/omega_h_mass_integrator.hpp"
#include "pcms/utility/arrays.hpp"
#include <Omega_h_array.hpp>
#include <memory>

namespace pcms
{
using omega_h::OmegaHLagrangeLayout;
} // namespace pcms

namespace pcms::transfer
{

namespace
{

void CheckApplyCompatible(const Field<Real>& source, const Field<Real>& target,
                          const OmegaHLagrangeLayout& source_layout,
                          const OmegaHLagrangeLayout& target_layout)
{
  if (&source.GetLayout() != &source_layout) {
    throw pcms_error(
      "OmegaHConservativeProjection::Apply: source field layout mismatch");
  }
  if (&target.GetLayout() != &target_layout) {
    throw pcms_error(
      "OmegaHConservativeProjection::Apply: target field layout mismatch");
  }

  if (source.GetData().GetValueType() != FieldValueType::Scalar ||
      target.GetData().GetValueType() != FieldValueType::Scalar) {
    throw pcms_error(
      "OmegaHConservativeProjection::Apply: only scalar fields are supported");
  }
}

} // namespace

OmegaHConservativeProjection::OmegaHConservativeProjection(
  std::shared_ptr<const FunctionSpace> source_space_ptr,
  std::shared_ptr<const FunctionSpace> target_space_ptr,
  MassMatrixType mass_matrix_type)
  : source_space_(std::move(source_space_ptr)),
    target_space_(std::move(target_space_ptr)),
    source_layout_(
      detail::ResolveOmegaHScalarSpace(*source_space_, 0, 1,
                                       "OmegaHConservativeProjection", "source")
        .layout),
    target_layout_(
      detail::ResolveOmegaHScalarSpace(*target_space_, 0, 1,
                                       "OmegaHConservativeProjection", "target")
        .layout)
{
  const FunctionSpace& source_space = *source_space_;
  const FunctionSpace& target_space = *target_space_;
  // The space-based constructor lets the integrator reuse the source space's
  // point search for the intersection instead of building another.
  rhs_integrator_ = std::make_unique<OmegaHIntersectionRHSIntegrator>(
    source_space, target_space);

  // The integration points are generated in source elements, so binding them
  // needs no search.
  evaluator_ =
    source_space.CreatePointEvaluator<Real>(source_space.GetGeometry()->Bind(
      rhs_integrator_->GetIntegrationPoints(),
      rhs_integrator_->IntegrationPointOwners()));

  // Mass integrator is only needed to build the solver; PETSc reference-counts
  // the matrix so it remains alive inside the KSP after this scope ends.
  OmegaHMassIntegrator mass_integrator(target_space, mass_matrix_type);
  solver_ = std::make_unique<GalerkinProjectionSolver>(mass_integrator,
                                                       *rhs_integrator_);
  target_values_ = Kokkos::View<Real**, DeviceMemorySpace>(
    "conservative_projection_target_values", target_layout_->GetNumDofHolder(),
    target_layout_->GetNumComponents());
}

// Defined here so that GalerkinProjectionSolver (forward-declared in the
// header) is a complete type when unique_ptr's destructor is instantiated.
OmegaHConservativeProjection::~OmegaHConservativeProjection() = default;

void OmegaHConservativeProjection::Apply(const Field<Real>& source,
                                         Field<Real>& target) const
{
  CheckApplyCompatible(source, target, *source_layout_, *target_layout_);
  if (&source.GetLayout() != source_layout_.get()) {
    throw pcms_error(
      "OmegaHConservativeProjection::Apply: source field layout mismatch");
  }
  if (source.GetData().GetValueType() != FieldValueType::Scalar) {
    throw pcms_error(
      "OmegaHConservativeProjection::Apply: only scalar fields are supported");
  }
  const int num_dof_holders = target_layout_->GetNumDofHolder();
  const int num_components = target_layout_->GetNumComponents();
  const auto values = pcms::MakeRank2View(target_values_);
  const auto solution = solver_->Solve(*evaluator_, source);
  const auto global_to_local = target_layout_->GetGlobalToLocalPermutation();
  const bool has_ghosts = target_layout_->HasGhosts();
  const auto owned_indices = omega_h::detail::OwnedEntities(
    static_cast<const omega_h::OmegaHGeometry&>(*target_layout_->GetGeometry()),
    target_layout_->GetDOFHolderEntityDim());
  Kokkos::parallel_for(
    "conservative_projection_scatter_solution",
    Kokkos::RangePolicy<DefaultExecutionSpace>(0, num_dof_holders),
    KOKKOS_LAMBDA(int o) {
      const LO i = has_ghosts ? owned_indices(o) : o;
      for (int c = 0; c < num_components; ++c) {
        values(o, c) = solution[global_to_local(i) * num_components + c];
      }
    });
  Kokkos::fence();
  target.SetDOFHolderDataUnchecked(MakeConstRank2View(target_values_));
  target.Synchronize();
}

} // namespace pcms::transfer
