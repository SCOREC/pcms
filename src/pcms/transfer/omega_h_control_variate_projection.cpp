#include "pcms/transfer/omega_h_control_variate_projection.hpp"
#include "pcms/transfer/conservative_projection_solver.hpp"
#include "pcms/transfer/omega_h_form_integrator_utils.hpp"
#include "pcms/transfer/omega_h_mass_integrator.hpp"
#include "pcms/transfer/omega_h_mc_rhs_integrator.hpp"
#include "pcms/utility/arrays.hpp"
#include <Kokkos_Core.hpp>
#include <Omega_h_array.hpp>

namespace pcms::transfer
{

namespace
{

const Geometry& SourceGeometry(const PointEvaluatorFactory& source)
{
  const auto geometry = source.GetGeometry();
  if (geometry == nullptr) {
    throw pcms_error(
      "OmegaHControlVariateProjection: the source has no geometry");
  }
  return *geometry;
}

} // namespace

OmegaHControlVariateProjection::OmegaHControlVariateProjection(
  std::shared_ptr<const PointEvaluatorFactory> source_ptr,
  std::shared_ptr<const FunctionSpace> target_space_ptr,
  int samples_per_element, uint64_t seed, MassMatrixType mass_matrix_type,
  std::shared_ptr<const CoordinateMap> to_source)
  : source_(std::move(source_ptr)),
    target_space_(std::move(target_space_ptr)),
    target_layout_(
      detail::ResolveOmegaHScalarSpace(
        *target_space_, 1, 1, "OmegaHControlVariateProjection", "target")
        .layout),
    rhs_integrator_(std::make_unique<OmegaHMonteCarloRHSIntegrator>(
      *target_space_, samples_per_element, seed)),
    interpolator_(source_, target_space_,
                  SourceGeometry(*source_).Bind(
                    target_space_->GetLayout()->GetDOFHolderCoordinates(),
                    OutOfBoundsPolicy{}, to_source)),
    control_variate_(target_space_->CreateFunction<Real>())
{
  const PointEvaluatorFactory& source = *source_;
  const FunctionSpace& target_space = *target_space_;
  // The source lives on another mesh, so it searches for the samples; the
  // target space is bound to them in their own elements, without a search.
  source_at_samples_ =
    source.CreatePointEvaluator<Real>(SourceGeometry(source).Bind(
      rhs_integrator_->GetIntegrationPoints(), OutOfBoundsPolicy{}, to_source));
  control_variate_at_samples_ =
    target_space.CreatePointEvaluator<Real>(target_space.GetGeometry()->Bind(
      rhs_integrator_->GetIntegrationPoints(),
      rhs_integrator_->IntegrationPointOwners()));

  // Mass integrator is only needed to build the solver; PETSc reference-counts
  // the matrix so it remains alive inside the KSP after this scope ends.
  OmegaHMassIntegrator mass_integrator(target_space, mass_matrix_type);
  solver_ = std::make_unique<GalerkinProjectionSolver>(mass_integrator,
                                                       *rhs_integrator_);

  target_values_ = Kokkos::View<Real**, DeviceMemorySpace>(
    "cv_target_values", target_layout_->GetNumDofHolder(),
    target_layout_->GetNumComponents());
  const auto num_samples =
    rhs_integrator_->GetIntegrationPoints().GetValues().extent(0);
  f_samples_ =
    Kokkos::View<Real**, DeviceMemorySpace>("cv_f_samples", num_samples, 1);
  residual_ =
    Kokkos::View<Real**, DeviceMemorySpace>("cv_residual", num_samples, 1);
}

// Defined here so that GalerkinProjectionSolver (forward-declared in the
// header) is a complete type when unique_ptr's destructor is instantiated.
OmegaHControlVariateProjection::~OmegaHControlVariateProjection() = default;

void OmegaHControlVariateProjection::Apply(const Field<Real>& source,
                                           Field<Real>& target) const
{
  const int num_dof_holders = target_layout_->GetNumDofHolder();
  const int num_components = target_layout_->GetNumComponents();

  // 1. Control variate: interpolate the source field onto the target space.
  interpolator_.Apply(source, control_variate_);

  // 2. Sample the source field and the control variate at the fixed Monte
  //    Carlo sample points; the stochastic RHS integrates the residual.
  const std::size_t num_samples = f_samples_.extent(0);
  // Shallow copies so the device lambda captures the views, not `this`.
  auto f_samples = f_samples_;
  auto residual = residual_;
  source_at_samples_->Evaluate(
    source, ValueView<Real, DeviceMemorySpace>(source.GetData().GetValueBasis(),
                                               pcms::MakeRank2View(f_samples)));
  control_variate_at_samples_->Evaluate(
    control_variate_, ValueView<Real, DeviceMemorySpace>(
                        control_variate_.GetData().GetValueBasis(),
                        pcms::MakeRank2View(residual)));
  Kokkos::parallel_for(
    "cv_residual", Kokkos::RangePolicy<DefaultExecutionSpace>(0, num_samples),
    KOKKOS_LAMBDA(int i) {
      residual(i, 0) = f_samples(i, 0) - residual(i, 0);
    });

  // 3. Project the residual: M * delta = r.
  const auto delta = solver_->Solve(MakeConstRank2View(residual));

  // 4. x = g + delta. delta is indexed by active PETSc row, while the field
  //    values are indexed by owned DOF holder.
  const auto g_nodal = control_variate_.GetDOFHolderData().GetValues();
  const auto global_to_local = target_layout_->GetGlobalToLocalPermutation();
  const bool has_ghosts = target_layout_->HasGhosts();
  const auto owned_indices = omega_h::detail::OwnedEntities(
    static_cast<const omega_h::OmegaHGeometry&>(*target_layout_->GetGeometry()),
    target_layout_->GetDOFHolderEntityDim());

  if (static_cast<int>(g_nodal.extent(0)) != num_dof_holders ||
      static_cast<int>(g_nodal.extent(1)) != num_components) {
    throw pcms_error("OmegaHControlVariateProjection::Apply: control variate "
                     "extents do not match the target layout");
  }

  const auto values = pcms::MakeRank2View(target_values_);
  Kokkos::parallel_for(
    "cv_add_correction",
    Kokkos::RangePolicy<DefaultExecutionSpace>(0, num_dof_holders),
    KOKKOS_LAMBDA(int o) {
      const LO i = has_ghosts ? owned_indices(o) : o;
      for (int c = 0; c < num_components; ++c) {
        values(o, c) =
          g_nodal(o, c) + delta[global_to_local(i) * num_components + c];
      }
    });
  Kokkos::fence();
  target.SetDOFHolderDataUnchecked(MakeConstRank2View(target_values_));
  target.Synchronize();
}

} // namespace pcms::transfer
