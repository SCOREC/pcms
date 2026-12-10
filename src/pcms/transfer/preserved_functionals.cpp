#include "pcms/transfer/preserved_functionals.hpp"
#include "pcms/field/analytic_function.hpp"
#include "pcms/field/detail/evaluate_transpose.hpp"
#include "pcms/field/detail/field_ops.hpp"
#include "pcms/utility/detail/coordinate_system.hpp"
#include "pcms/geometry/detail/quadrature.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/transfer/moments.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/assert.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>

namespace pcms::transfer::detail
{

namespace
{

using Weights = Kokkos::View<Real***, Kokkos::LayoutRight, DeviceMemorySpace>;
using Values = Rank2View<const Real, DeviceMemorySpace>;

// the solution of m x = b, m n x n row-major (or its transpose), by Gaussian
// elimination with partial pivoting
std::vector<Real> SolveDense(std::vector<Real> m, std::vector<Real> b,
                             bool transpose)
{
  const std::size_t n = b.size();
  const auto at = [&](std::size_t i, std::size_t j) -> Real& {
    return transpose ? m[j * n + i] : m[i * n + j];
  };
  for (std::size_t c = 0; c < n; ++c) {
    std::size_t pivot = c;
    for (std::size_t r = c + 1; r < n; ++r) {
      if (std::abs(at(r, c)) > std::abs(at(pivot, c))) {
        pivot = r;
      }
    }
    for (std::size_t k = 0; k < n; ++k) {
      std::swap(at(c, k), at(pivot, k));
    }
    std::swap(b[c], b[pivot]);
    for (std::size_t r = c + 1; r < n; ++r) {
      const Real f = at(r, c) / at(c, c);
      for (std::size_t k = c; k < n; ++k) {
        at(r, k) -= f * at(c, k);
      }
      b[r] -= f * b[c];
    }
  }
  for (std::size_t c = n; c-- > 0;) {
    for (std::size_t k = c + 1; k < n; ++k) {
      b[c] -= at(c, k) * b[k];
    }
    b[c] /= at(c, c);
  }
  return b;
}

// whether the pivots of the elimination of m stay above a round-off fraction
// of its largest entry
bool Regular(std::vector<Real> m, std::size_t n)
{
  Real largest = 0;
  for (const Real v : m) {
    largest = std::max(largest, std::abs(v));
  }
  for (std::size_t c = 0; c < n; ++c) {
    std::size_t pivot = c;
    for (std::size_t r = c + 1; r < n; ++r) {
      if (std::abs(m[r * n + c]) > std::abs(m[pivot * n + c])) {
        pivot = r;
      }
    }
    if (!(std::abs(m[pivot * n + c]) > 1e-12 * largest)) {
      return false;
    }
    for (std::size_t k = 0; k < n; ++k) {
      std::swap(m[c * n + k], m[pivot * n + k]);
    }
    for (std::size_t r = c + 1; r < n; ++r) {
      const Real f = m[r * n + c] / m[c * n + c];
      for (std::size_t k = c; k < n; ++k) {
        m[r * n + k] -= f * m[c * n + k];
      }
    }
  }
  return true;
}

// the form of the source's integrals: the rule on the target's geometry, or
// the source space's own
BilinearForm SourceForm(std::shared_ptr<const PointEvaluatorFactory> source,
                        const std::shared_ptr<const FunctionSpace>& target,
                        std::optional<Quadrature> rule,
                        OutOfBoundsPolicy policy)
{
  auto test = target;
  if (!rule) {
    auto space = std::dynamic_pointer_cast<const FunctionSpace>(source);
    if (space == nullptr || !space->HasQuadrature()) {
      throw pcms_error("CreateProjection: preserved functionals need a "
                       "source space with a quadrature, or a "
                       "source_integration");
    }
    test = std::move(space);
  }
  if (!pcms::detail::SameCoordinateSystem(test->GetCoordinateSystem(),
                                          target->GetCoordinateSystem())) {
    throw pcms_error("CreateProjection: preserved functionals need a source "
                     "in the target's coordinate system");
  }
  return BilinearForm(
    std::move(test), std::move(source),
    FormOptions{.quadrature = std::move(rule), .policy = policy});
}

// w(p, k * components + c, c) = m(p, k)
void PlaceMonomials(Values m, const Weights& w)
{
  const auto nc = static_cast<int64_t>(w.extent(2));
  Kokkos::parallel_for(
    "pcms::PreservedFunctionals::PlaceMonomials",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0},
      {static_cast<int64_t>(m.extent(0)), static_cast<int64_t>(m.extent(1))}),
    KOKKOS_LAMBDA(const int64_t p, const int64_t k) {
      for (int64_t c = 0; c < nc; ++c) {
        w(p, k * nc + c, c) = m(p, k);
      }
    });
}

// w(p, j + c, c) = q(p, c) with `split`, else w(p, j, c) = q(p, c)
void PlaceFunction(Values q, const Weights& w, int64_t j, bool split)
{
  Kokkos::parallel_for(
    "pcms::PreservedFunctionals::PlaceFunction",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0},
      {static_cast<int64_t>(q.extent(0)), static_cast<int64_t>(q.extent(1))}),
    KOKKOS_LAMBDA(const int64_t p, const int64_t c) {
      w(p, split ? j + c : j, c) = q(p, c);
    });
}

// sums[j] = sum over p of weight(p) f(p, c) w(p, j, c)
struct FunctionalSums
{
  using value_type = Real[];
  using size_type = std::size_t;

  size_type value_count;
  Kokkos::View<const Real*, DeviceMemorySpace> weight;
  Values f;
  Weights w;

  KOKKOS_FUNCTION void operator()(std::size_t p, value_type sums) const
  {
    for (std::size_t j = 0; j < value_count; ++j) {
      for (std::size_t c = 0; c < w.extent(2); ++c) {
        sums[j] += weight(p) * f(p, c) * w(p, j, c);
      }
    }
  }
};

// the sums over the ranks of the dot products of x with each of `fields`
std::vector<Real> Dots(const std::vector<Function<Real>>& fields,
                       const Field<Real>& x)
{
  std::vector<Real> dots;
  dots.reserve(fields.size());
  for (const auto& field : fields) {
    dots.push_back(pcms::detail::DotProdLocal(field.GetData(), x.GetData()));
  }
  pcms::detail::SumOverRanks(x.GetData(), std::span<Real>(dots));
  return dots;
}

} // namespace

PreservedFunctionals::PreservedFunctionals(
  const Preserve& preserve, std::shared_ptr<const PointEvaluatorFactory> source,
  const std::shared_ptr<const FunctionSpace>& target,
  std::optional<Quadrature> source_rule, const LinearSolver& solver,
  OutOfBoundsPolicy policy)
  : source_form_(
      SourceForm(std::move(source), target, std::move(source_rule), policy))
{
  const BilinearForm target_form(target);
  const auto& system = target->GetCoordinateSystem();
  const int nc = target->GetLayout()->GetNumComponents();
  // the functions whose values are the weights of the functionals, and how
  // they map onto the functionals
  std::optional<Function<Real>> monomials;
  std::vector<Function<Real>> interpolated;
  std::vector<std::pair<const Function<Real>*, int64_t>> functions;
  bool split = false;
  int64_t count = 0;
  if (const auto* moments = std::get_if<Moments>(&preserve)) {
    const int reproduced = target->ReproducedPolynomialDegree();
    if (moments->degree < -1) {
      throw pcms_error("CreateProjection: the degree of the moments must be "
                       "-1 or more");
    }
    const int degree =
      moments->degree >= 0 ? moments->degree : std::max(reproduced, 0);
    const auto set = CreateMonomials(system->Dimension(), degree);
    auto all = CentredMonomials(target_form, set);
    const auto k = static_cast<int>(set.degrees.size());
    monomials.emplace(
      CreateAnalyticFunction<Real>(all, system, ValueBasis::Scalar(), k));
    split = true;
    count = static_cast<int64_t>(k) * nc;
    // the monomials a nodal target space does not reproduce, interpolated in
    // it
    const auto space = CreateAnalyticSpace(system, ValueBasis::Scalar(), nc);
    auto m = space->CreateFunction(all);
    std::unique_ptr<TransferOperator<Real>> interpolate;
    interpolated.reserve(static_cast<std::size_t>(k));
    for (int i = 0; i < k; ++i) {
      if (set.degrees[i] <= reproduced || !target->HasNodalDOFs()) {
        continue;
      }
      if (interpolate == nullptr) {
        interpolate = CreateInterpolator<Real>(space, target);
      }
      AnalyticFunctor<MonomialValues>(m).monomial = i;
      auto& q = interpolated.emplace_back(target->CreateFunction<Real>());
      interpolate->Apply(m, q);
      functions.emplace_back(&q, static_cast<int64_t>(i) * nc);
    }
  } else {
    for (const auto& q : std::get<PreservedFunctions>(preserve).functions) {
      if (q == nullptr || &q->GetLayout() != target->GetLayout().get()) {
        throw pcms_error("CreateProjection: the preserved functions must be "
                         "functions of the target space");
      }
      functions.emplace_back(q.get(), count++);
    }
  }
  // w_j at the points of `form`
  const auto weights_at = [&](const BilinearForm& form) {
    Weights w("pcms_preserved_weights", form.GetQuadrature().weights.extent(0),
              count, nc);
    if (monomials) {
      const auto at_points = form.WithTrial(monomials->GetSpacePtr());
      PlaceMonomials(at_points.EvaluateTrial(*monomials).GetValues(), w);
    }
    if (!functions.empty()) {
      const auto at_points = form.WithTrial(target);
      for (const auto& [q, j] : functions) {
        PlaceFunction(at_points.EvaluateTrial(*q).GetValues(), w, j, split);
      }
    }
    return w;
  };
  weights_ = weights_at(source_form_);

  // a_j = E^T W w_j on the target's own rule, P_j = M^-1 a_j, G = A^T P
  const auto on_target = weights_at(target_form);
  Kokkos::View<Real**, DeviceMemorySpace> slice("pcms_preserved_slice",
                                                on_target.extent(0), nc);
  for (int64_t j = 0; j < count; ++j) {
    Kokkos::deep_copy(slice,
                      Kokkos::subview(on_target, Kokkos::ALL, j, Kokkos::ALL));
    auto& a = functionals_.emplace_back(target->CreateFunction<Real>());
    target_form.Assemble(
      ValueView<const Real, DeviceMemorySpace>(a.GetData().GetValueBasis(),
                                               MakeConstRank2View(slice)),
      a);
    solver.Solve(a, shapes_.emplace_back(target->CreateFunction<Real>()));
  }
  for (const auto& a : functionals_) {
    const auto row = Dots(shapes_, a);
    gram_.insert(gram_.end(), row.begin(), row.end());
  }
  if (!Regular(gram_, functionals_.size())) {
    throw pcms_error("CreateProjection: the preserved functionals are "
                     "linearly dependent on the target space");
  }
}

void PreservedFunctionals::Correct(const Field<Real>& u, Field<Real>& x) const
{
  // u at the source's points, in the target's units
  const auto& evaluator = source_form_.TrialEvaluator();
  ValueBasis basis = evaluator.OutputBasis(u.GetData().GetValueBasis());
  basis.units = x.GetData().GetValueBasis().units;
  if (basis != x.GetData().GetValueBasis()) {
    throw pcms_error("GalerkinProjection::Apply: preserved functionals need "
                     "the source's values in the target's value basis");
  }
  auto f = Samples(weights_.extent(0), weights_.extent(2));
  evaluator.EvaluateInBasis(
    u, ValueView<Real, DeviceMemorySpace>(basis, MakeRank2View(f)));
  const auto& quadrature = source_form_.GetQuadrature();
  const FunctionalSums sums{functionals_.size(), quadrature.weights,
                            MakeConstRank2View(f), weights_};
  std::vector<Real> residual(functionals_.size());
  Kokkos::parallel_reduce(
    "pcms::PreservedFunctionals::Correct",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(
      0, quadrature.weights.extent(0)),
    sums,
    Kokkos::View<Real*, HostMemorySpace, Kokkos::MemoryUnmanaged>(
      residual.data(), residual.size()));
  pcms::detail::SumOverRanks(*quadrature.points->GetGeometry(), residual);
  const auto on_target = Dots(functionals_, x);
  for (std::size_t j = 0; j < residual.size(); ++j) {
    residual[j] -= on_target[j];
  }
  const auto lambda = SolveDense(gram_, std::move(residual), false);
  for (std::size_t j = 0; j < lambda.size(); ++j) {
    pcms::detail::LinearSum(lambda[j], shapes_[j].GetData(), Real(1),
                            x.GetData(), x.GetData());
  }
}

const Kokkos::View<Real**, DeviceMemorySpace>& PreservedFunctionals::Samples(
  std::size_t points, std::size_t components) const
{
  if (samples_.extent(0) != points || samples_.extent(1) != components) {
    samples_ = Kokkos::View<Real**, DeviceMemorySpace>("pcms_preserved_samples",
                                                       points, components);
  }
  return samples_;
}

bool PreservedFunctionals::SupportsTranspose() const noexcept
{
  return source_form_.TrialEvaluator().SupportsTranspose();
}

std::vector<Real> PreservedFunctionals::Multipliers(const Field<Real>& v) const
{
  return SolveDense(gram_, Dots(shapes_, v), true);
}

void PreservedFunctionals::SubtractFunctionals(const std::vector<Real>& mu,
                                               Field<Real>& v) const
{
  for (std::size_t j = 0; j < mu.size(); ++j) {
    pcms::detail::LinearSum(-mu[j], functionals_[j].GetData(), Real(1),
                            v.GetData(), v.GetData());
  }
}

void PreservedFunctionals::AddSourceTranspose(const std::vector<Real>& mu,
                                              const ValueBasis& basis,
                                              Field<Real>& functional) const
{
  const auto& weight = source_form_.GetQuadrature().weights;
  const auto w = weights_;
  Samples(w.extent(0), w.extent(2));
  Kokkos::View<Real*, DeviceMemorySpace> m("pcms_preserved_mu", mu.size());
  Kokkos::deep_copy(
    m, Kokkos::View<const Real*, HostMemorySpace, Kokkos::MemoryUnmanaged>(
         mu.data(), mu.size()));
  const auto samples = samples_;
  Kokkos::parallel_for(
    "pcms::PreservedFunctionals::AddSourceTranspose",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0},
      {static_cast<int64_t>(w.extent(0)), static_cast<int64_t>(w.extent(2))}),
    KOKKOS_LAMBDA(const int64_t p, const int64_t c) {
      Real sum = 0;
      for (std::size_t j = 0; j < m.extent(0); ++j) {
        sum += m(j) * w(p, j, c);
      }
      samples(p, c) = weight(p) * sum;
    });
  ValueBasis written =
    source_form_.TrialBasis(functional.GetData().GetValueBasis());
  written.units = basis.units;
  pcms::detail::EvaluateTranspose(source_form_.TrialEvaluator(),
                                  ValueView<const Real, DeviceMemorySpace>(
                                    written, MakeConstRank2View(samples)),
                                  functional, Real(1));
}

} // namespace pcms::transfer::detail
