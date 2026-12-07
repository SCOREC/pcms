#include "pcms/transfer/linear_solver.hpp"
#include "pcms/configuration.hpp"
#include "pcms/field/detail/field_ops.hpp"
#include "pcms/field/point_rows.hpp"
#ifdef PCMS_ENABLE_PETSC
#include "pcms/transfer/petsc_solver.hpp"
#endif
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/assert.hpp"
#include <Kokkos_Core.hpp>
#include <cstdint>
#include <limits>
#include <utility>

namespace pcms::transfer::detail
{

namespace
{

constexpr Real RowSumTolerance = 1e-12;

// whether every owned coefficient, on every rank, exceeds a round-off
// fraction of the largest magnitude (collective)
bool AllPositive(const Field<Real>& values)
{
  return pcms::detail::Min(values) >
         RowSumTolerance * pcms::detail::MaxNorm(values);
}

// whether the form's rule is sampled: a basis function may have no point
bool Sampled(const BilinearForm& form)
{
  return form.GetQuadrature().degree < 0;
}

// `values` where they are not zero, else +infinity; with `ones`, 1 in place
// of the values
Function<Real> InfinityOnZeros(const Function<Real>& values, bool ones)
{
  const auto in = values.GetDOFHolderData().GetValues();
  Kokkos::View<Real**, DeviceMemorySpace> out(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "pcms_masked"),
    in.extent(0), in.extent(1));
  Kokkos::parallel_for(
    "pcms::transfer::InfinityOnZeros",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0},
      {static_cast<int64_t>(in.extent(0)), static_cast<int64_t>(in.extent(1))}),
    KOKKOS_LAMBDA(const int64_t i, const int64_t c) {
      const Real v = in(i, c);
      out(i, c) =
        v == 0 ? Kokkos::Experimental::infinity_v<Real> : (ones ? Real(1) : v);
    });
  auto result = values.GetSpace().CreateFunction<Real>(
    "", values.GetData().GetValueBasis());
  result.SetDOFHolderDataUnchecked(MakeConstRank2View(out));
  return result;
}

// lumped = B 1 in `basis`; whether it is positive. A sampled form gives
// +infinity on the rows without points, and the mask of those rows, and a
// non-negative form is positive.
bool Lump(const BilinearForm& form, const ValueBasis& basis,
          Function<Real>& lumped, std::optional<Function<Real>>* mask = nullptr)
{
  auto ones = form.TestSpace()->CreateFunction<Real>("", basis);
  pcms::detail::Const(Real(1), ones);
  form.Apply(ones, lumped);
  if (!Sampled(form)) {
    return AllPositive(lumped);
  }
  const bool positive = pcms::detail::Min(lumped) >= 0;
  if (mask != nullptr) {
    mask->emplace(InfinityOnZeros(lumped, true));
  }
  lumped = InfinityOnZeros(lumped, false);
  return positive;
}

// x = b / (B 1)
class LumpedSolver final : public LinearSolver
{
public:
  explicit LumpedSolver(const BilinearForm& form) : form_(form)
  {
    InBasis(
      form_.TestSpace()->CreateFunction<Real>().GetData().GetValueBasis());
  }

  void Solve(const Field<Real>& functional,
             Field<Real>& solution) const override
  {
    pcms::detail::Div(functional, InBasis(functional.GetData().GetValueBasis()),
                      solution);
  }

private:
  const Function<Real>& InBasis(const ValueBasis& basis) const
  {
    if (!lumped_ || lumped_->GetData().GetValueBasis() != basis) {
      lumped_.emplace(form_.TestSpace()->CreateFunction<Real>("", basis));
      if (!Lump(form_, basis, *lumped_)) {
        lumped_.reset();
        throw pcms_error("LinearSolver: a row sum of the lumped form is not "
                         "positive; lumping needs a non-negative basis");
      }
    }
    return *lumped_;
  }

  const BilinearForm& form_;
  mutable std::optional<Function<Real>> lumped_;
};

// whether the assembled solve applies to `form`
bool CanAssemble([[maybe_unused]] const BilinearForm& form)
{
#ifdef PCMS_ENABLE_PETSC
  return !Sampled(form) && !form.TestSpace()->GetLayout()->IsDistributed() &&
         !form.UsesMetric() &&
         pcms::detail::AsRowsSource(form.TestEvaluator()) != nullptr;
#else
  return false;
#endif
}

} // namespace

void RequireCoefficientOperations(
  const std::shared_ptr<const FunctionSpace>& space, const std::string& caller)
{
  auto probe = space->CreateFunction<Real>();
  try {
    pcms::detail::Const(Real(0), probe);
  } catch (const pcms_error&) {
    throw pcms_error(caller + ": the field data of the target space provides "
                              "no coefficient operations");
  }
}

CgSolver::CgSolver(const BilinearForm& form, Real relative_tolerance,
                   int max_iterations)
  : form_(form),
    relative_tolerance_(relative_tolerance),
    max_iterations_(max_iterations)
{
}

CgSolver::Scratch& CgSolver::InBasis(const ValueBasis& basis) const
{
  if (scratch_ == nullptr ||
      scratch_->residual.GetData().GetValueBasis() != basis) {
    const auto& space = *form_.TestSpace();
    scratch_ = std::make_unique<Scratch>(Scratch{
      space.CreateFunction<Real>("", basis),
      space.CreateFunction<Real>("", basis),
      space.CreateFunction<Real>("", basis),
      space.CreateFunction<Real>("", basis), std::nullopt, std::nullopt});
    auto& lumped =
      scratch_->lumped.emplace(space.CreateFunction<Real>("", basis));
    if (!Lump(form_, basis, lumped, &scratch_->mask)) {
      scratch_->lumped.reset();
    }
  }
  return *scratch_;
}

void CgSolver::Solve(const Field<Real>& functional, Field<Real>& solution) const
{
  auto& scratch = InBasis(solution.GetData().GetValueBasis());
  auto& r = scratch.residual;
  auto& p = scratch.direction;
  auto& ap = scratch.image;
  auto& z = scratch.preconditioned;
  // the rows without quadrature points of a sampled form are dropped
  const auto masked = [&](const Field<Real>& in, Field<Real>& out) {
    if (scratch.mask) {
      pcms::detail::Div(in, *scratch.mask, out);
    } else {
      pcms::detail::Scale(Real(1), in, out);
    }
  };
  const auto precondition = [&]() {
    if (scratch.lumped) {
      pcms::detail::Div(r, *scratch.lumped, z);
    } else {
      masked(r, z);
    }
  };
  iterations_ = 0;
  pcms::detail::Const(Real(0), solution);
  masked(functional, r);
  const Real target = relative_tolerance_ * pcms::detail::EuclideanNorm(r);
  if (pcms::detail::EuclideanNorm(r) <= target) {
    return;
  }
  precondition();
  pcms::detail::Scale(Real(1), z, p);
  Real rz = pcms::detail::Apply(r, z);
  const int max_iterations =
    max_iterations_ > 0
      ? max_iterations_
      : static_cast<int>(form_.TestSpace()->GetLayout()->GlobalSize());
  for (int iteration = 1; iteration <= max_iterations; ++iteration) {
    form_.Apply(p, ap);
    const Real curvature = pcms::detail::Apply(ap, p);
    if (!(curvature > 0)) {
      break;
    }
    const Real alpha = rz / curvature;
    pcms::detail::LinearSum(alpha, p, Real(1), solution, solution);
    pcms::detail::LinearSum(-alpha, ap, Real(1), r, r);
    if (pcms::detail::EuclideanNorm(r) <= target) {
      iterations_ = iteration;
      return;
    }
    precondition();
    const Real rz_next = pcms::detail::Apply(r, z);
    pcms::detail::LinearSum(Real(1), z, rz_next / rz, p, p);
    rz = rz_next;
  }
  throw pcms_error("CgSolver: the conjugate gradients did not converge");
}

std::unique_ptr<LinearSolver> CreateLinearSolver(
  const BilinearForm& form, MassMatrixType type,
  const pcms::LinearSolveOptions& options)
{
  if (!form.IsSquare()) {
    throw pcms_error("CreateLinearSolver: the form is not square");
  }
  RequireCoefficientOperations(form.TestSpace(), "CreateLinearSolver");
  if (type == MassMatrixType::Lumped) {
    return std::make_unique<LumpedSolver>(form);
  }
  if (options.method == pcms::LinearSolveOptions::Method::Assembled &&
      Sampled(form)) {
    throw pcms_error("CreateLinearSolver: the assembled solve needs a "
                     "polynomial-exact quadrature");
  }
  if (options.method == pcms::LinearSolveOptions::Method::Assembled ||
      (options.method == pcms::LinearSolveOptions::Method::Automatic &&
       CanAssemble(form))) {
#ifdef PCMS_ENABLE_PETSC
    return CreatePetscSolver(form, options);
#else
    throw pcms_error("CreateLinearSolver: the assembled solve needs PETSc; "
                     "configure PCMS with -DPCMS_ENABLE_PETSC=ON or use the "
                     "MatrixFree method");
#endif
  }
  return std::make_unique<CgSolver>(form, options.relative_tolerance,
                                    options.max_iterations);
}

} // namespace pcms::transfer::detail
