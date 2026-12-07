// compare: every way PCMS transfers a field onto another mesh, side by side.
//
// A smooth field, linear Lagrange on a fine triangle mesh of the unit square,
// is transferred onto linear Lagrange on a coarser mesh whose vertices do not
// line up with the fine one. Interpolation reads the source at the target's
// vertices. A projection is the best approximation in the L2 norm: it solves
// M x = b, b_i the integral of the source times the target's basis function
// i, and the options choose how those integrals are taken:
//
//   - integration: Gauss on the target's cells (the default), the exact
//     Intersection of the two meshes, MonteCarlo samples, or any Quadrature;
//   - control_variate: a cheap transfer g subtracted from the source before a
//     sampled integration and added back after, so that the samples see only
//     the small residual;
//   - mass: the mass matrix M, consistent or lumped, and its integration.
//
// Any transfer, interpolation or projection, can then be wrapped by
// CreateConstrained, which makes its result hold the source's moments, the
// integrals of the source times 1, x and y, exactly: the L2-orthogonal
// projection of the result onto the fields with those moments.
//
// Each row prints the L2 error against the closed form and the errors of the
// 0th and 1st moments. main.py next to this file is the same program in
// Python.

#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/field/preserve.hpp>
#include <pcms/geometry/quadrature.hpp>
#include <pcms/transfer/constrained.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/scope_guard.hpp>

#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace
{

using pcms::Real;

// cells per side of the source and the target meshes
constexpr int SourceDivisions = 24;
constexpr int TargetDivisions = 10;

// the Monte Carlo rules: samples per target cell, and their seed
constexpr int Samples = 4;
constexpr std::uint64_t Seed = 2026;

// A preserved moment is exact to round-off; below this it prints as such.
constexpr Real RoundOff = 1e-13;
constexpr Real MomentTolerance = 1e-12;

/// The moment errors of `target` against `source`: the 0th, and the largest
/// of the 1st.
std::pair<Real, Real> MomentErrors(const pcms::Function<Real>& source,
                                   const pcms::Function<Real>& target)
{
  // MomentResiduals integrates u (1, x, y) over each function's own
  // quadrature, the source's on the source mesh and the target's on the
  // target mesh, and returns the differences [monomial][component].
  const auto residuals =
    pcms::MomentResiduals(source, target).residuals.GetValues();
  Real first = 0.0;
  for (std::size_t m = 1; m < residuals.extent(0); ++m) {
    first = std::max(first, std::fabs(residuals(m, 0)));
  }
  return {std::fabs(residuals(0, 0)), first};
}

std::string Format(Real value)
{
  if (value < RoundOff) {
    return "< 1e-13";
  }
  char text[16];
  std::snprintf(text, sizeof(text), "%.2e", value);
  return text;
}

bool Run(Omega_h::Library& library)
{
  // ## The meshes, the spaces and the source
  //
  // Both spaces are Omega_h's own linear Lagrange spaces: a projection
  // integrates against the target's basis functions, which needs the
  // transpose of the target's evaluation, and Intersection needs Omega_h
  // meshes on both sides.
  const auto cartesian = pcms::csys::CreateCartesian(2);
  auto source_mesh =
    Omega_h::build_box(library.world(), OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0,
                       SourceDivisions, SourceDivisions, 0);
  auto target_mesh =
    Omega_h::build_box(library.world(), OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0,
                       TargetDivisions, TargetDivisions, 0);
  const auto source_geometry =
    pcms::omega_h::CreateGeometry(source_mesh, cartesian);
  const auto target_geometry =
    pcms::omega_h::CreateGeometry(target_mesh, cartesian);
  const pcms::LagrangeOptions native{.backend = pcms::LagrangeBackend::OmegaH};
  const auto source_space =
    pcms::CreateLagrangeSpace(source_geometry, 1, 1, native);
  const auto target_space =
    pcms::CreateLagrangeSpace(target_geometry, 1, 1, native);

  const auto exact = KOKKOS_LAMBDA(const pcms::AnalyticPoint& x)
  {
    return Kokkos::exp(x(0)) * Kokkos::sin(Kokkos::numbers::pi * x(1));
  };
  auto source = source_space->CreateFunction<Real>("u");
  pcms::Interpolate(exact, source);

  // ## The table
  //
  // Each row applies a transfer operator, made once, to the source and
  // measures the result. `l2_bound` is a loose bound on the row's L2 error;
  // `exact_degree` is the highest moment degree the row must hold to round-off
  // (-1: none).
  bool ok = true;
  std::printf("%-42s %9s %9s %9s  %s\n", "method", "L2 error", "0th mom.",
              "1st mom.", "notes");
  const auto row = [&](const char* method,
                       const pcms::TransferOperator<Real>& transfer,
                       Real l2_bound, int exact_degree, const char* notes) {
    auto target = target_space->CreateFunction<Real>("u");
    transfer.Apply(source, target);
    const Real l2 = pcms::L2NormDifference(target, exact);
    const auto [zeroth, first] = MomentErrors(source, target);
    std::printf("%-42s %9s %9s %9s  %s\n", method, Format(l2).c_str(),
                Format(zeroth).c_str(), Format(first).c_str(), notes);
    if (!(l2 < l2_bound)) {
      std::fprintf(stderr, "FAILED: %s: L2 error %.2e above %.0e\n", method, l2,
                   l2_bound);
      ok = false;
    }
    if ((exact_degree >= 0 && !(zeroth < MomentTolerance)) ||
        (exact_degree >= 1 && !(first < MomentTolerance))) {
      std::fprintf(stderr, "FAILED: %s: moments not exact\n", method);
      ok = false;
    }
    return target;
  };

  // ## Interpolation, the baseline
  //
  // The source's values at the target's vertices: the cheapest transfer, and
  // the moments are only as good as the target mesh resolves the field.
  const std::shared_ptr<const pcms::TransferOperator<Real>> interpolation =
    pcms::CreateInterpolator<Real>(source_space, target_space);
  row("interpolation", *interpolation, 2e-2, -1,
      "values at the target's vertices");

  // ## Projection with the default options
  //
  // Gauss quadrature on the target's cells and the consistent mass matrix.
  // The Gauss rule does not see the kinks of the source inside the target's
  // cells, so the moments are off by that much. The operator is kept: it is
  // the control variate of a row below.
  const std::shared_ptr<const pcms::TransferOperator<Real>> gauss =
    pcms::CreateProjection(source_space, target_space);
  row("projection (Gauss)", *gauss, 2e-2, -1,
      "Gauss misses the source's kinks");

  // ## Exact integration
  //
  // Intersection integrates over the pieces the two meshes cut each other
  // into, on which the source is a polynomial: the integrals are exact, and
  // so are the moments, to the tolerance of the mass solve.
  row("Intersection",
      *pcms::CreateProjection(source_space, target_space,
                              {.integration = pcms::Intersection{}}),
      2e-2, -1, "exact integrals over the cut cells");

  // ## Monte Carlo integration
  //
  // MonteCarlo{n, seed} takes n uniform random points in each target cell;
  // a cell's points depend only on the seed and its global id, so on a
  // partitioned mesh the result is the same on any number of ranks.
  // Without a control variate the projection sees the sampling noise of
  // the whole field.
  const pcms::MonteCarlo monte_carlo{Samples, Seed};
  using Operator = std::shared_ptr<const pcms::TransferOperator<Real>>;
  const Operator no_control = pcms::CreateProjection(
    source_space, target_space,
    {.integration = monte_carlo, .control_variate = pcms::NoControlVariate{}});
  row("MonteCarlo, no control var.", *no_control, 1.0, -1,
      "sampling noise of the whole field");

  // A sampled integration has a control variate by default: the
  // interpolation onto the target, whose projection is exact, so that the
  // samples integrate only the residual source - interpolant.
  const Operator sampled = pcms::CreateProjection(source_space, target_space,
                                                  {.integration = monte_carlo});
  row("MonteCarlo", *sampled, 2e-2, -1, "default control variate: interpolant");

  // Any transfer operator from the source onto the target space can be the
  // control variate, here the Gauss projection made above.
  const Operator gauss_control = pcms::CreateProjection(
    source_space, target_space,
    {.integration = monte_carlo, .control_variate = gauss});
  row("MonteCarlo, Gauss control var.", *gauss_control, 2e-2, -1,
      "control variate: an operator");

  // CrossFit fits the control variate to the samples themselves: those of
  // each fold see a fit of the others, which keeps the integral unbiased
  // with no transfer but the samples.
  const Operator cross_fit = pcms::CreateProjection(
    source_space, target_space,
    {.integration = monte_carlo, .control_variate = pcms::CrossFit{}});
  row("MonteCarlo, CrossFit", *cross_fit, 2e-1, -1,
      "control variate fitted to the samples");

  // The mass matrix may be sampled too: with the right-hand side's
  // MonteCarlo rule it is integrated on the same points, which makes the
  // projection a least-squares fit to the samples. The fit reproduces the
  // target's functions exactly, so a control variate changes nothing, and
  // its bias, from inverting a sampled matrix, is small. It needs enough
  // samples in each basis function's support: with one per cell the fit is
  // poorly determined and some seeds give large errors.
  const Operator sampled_mass = pcms::CreateProjection(
    source_space, target_space,
    {.integration = monte_carlo, .mass = {.integration = monte_carlo}});
  row("MonteCarlo, sampled mass", *sampled_mass, 2e-2, -1,
      "least squares on the samples");
  const pcms::MonteCarlo one_sample{1, Seed};
  const Operator sparse_mass = pcms::CreateProjection(
    source_space, target_space,
    {.integration = one_sample, .mass = {.integration = one_sample}});
  row("MonteCarlo 1/cell, sampled mass", *sparse_mass, 1.0, -1,
      "too few samples per basis function");

  // Integration also takes a Quadrature: points bound on the target's
  // geometry with their weights, e.g. a quasi-random rule or particles. Its
  // `degree` says whether it is sampled (-1), and the defaults follow: this
  // Monte Carlo rule gives the MonteCarlo row exactly.
  row("Quadrature (MonteCarlo rule)",
      *pcms::CreateProjection(source_space, target_space,
                              {.integration = pcms::CreateMonteCarloQuadrature(
                                 target_geometry, Samples, Seed)}),
      2e-2, -1, "same as the MonteCarlo row");

  // ## Exact moments: CreateConstrained
  //
  // CreateConstrained wraps any transfer: its result, with the component along
  // the moments replaced by that of the source, the smallest change in L2. The
  // moments then hold to round-off whatever the integration, and the error of
  // a Monte Carlo projection lies only in the rest: each Monte Carlo row
  // above, constrained, keeps its L2 error.
  const std::vector<pcms::LinearConstraint> moments{pcms::Moments{}};
  row("Gauss + moments", *pcms::CreateConstrained(gauss, moments), 2e-2, 1,
      "CreateConstrained(projection)");
  struct Constrained
  {
    const char* method;
    Operator transfer;
    Real l2_bound;
  };
  for (const auto& [method, transfer, l2_bound] :
       {Constrained{"MonteCarlo, no control var. + moments", no_control, 1.0},
        Constrained{"MonteCarlo + moments", sampled, 2e-2},
        Constrained{"MonteCarlo, Gauss control var. + moments", gauss_control,
                    2e-2},
        Constrained{"MonteCarlo, CrossFit + moments", cross_fit, 2e-1},
        Constrained{"MonteCarlo, sampled mass + moments", sampled_mass, 2e-2},
        Constrained{"MonteCarlo 1/cell, sampled mass + moments", sparse_mass,
                    1.0}}) {
    row(method, *pcms::CreateConstrained(transfer, moments), l2_bound, 1, "");
  }

  // On an interpolation, the total alone (Moments{0}) is the classic global
  // fix-up: one constant shift.
  row("interpolation + total",
      *pcms::CreateConstrained(interpolation, {pcms::Moments{0}}), 2e-2, 0,
      "global fix-up: a constant shift");

  // ## The lumped mass matrix and bounds
  //
  // The lumped mass matrix is the diagonal of its row sums: each value is a
  // weighted mean of the source over its basis function's support, so the
  // result stays within the source's bounds and, with exact integrals, keeps
  // the total; it smears the field. The operator says so: its properties hold
  // Moments{0} and `bounded`, so constraining it to the total is a no-op.
  // Asking for the 1st moments too moves the result along x and y, which
  // can leave the bounds: bounds and exact 1st moments are a trade-off.
  const std::shared_ptr<const pcms::TransferOperator<Real>> lumped_operator =
    pcms::CreateProjection(source_space, target_space,
                           {.integration = pcms::Intersection{},
                            .mass = {.type = pcms::MassMatrixType::Lumped}});
  const auto lumped_total =
    pcms::CreateConstrained(lumped_operator, {pcms::Moments{0}});
  const auto lumped = row("Intersection, lumped", *lumped_total, 1e-1, 0,
                          "the total stage is skipped");
  row("Intersection, lumped + moments",
      *pcms::CreateConstrained(lumped_operator, moments), 1e-1, 1,
      "exact 1st moments, bounds not guaranteed");
  if (!lumped_total->GetProperties().bounded) {
    std::fprintf(stderr, "FAILED: the lumped projection is not bounded\n");
    ok = false;
  }

  const auto bounds = [](const pcms::Function<Real>& u) {
    const auto values = u.GetDOFHolderDataHost().GetValues();
    Real low = values(0, 0);
    Real high = values(0, 0);
    for (std::size_t i = 0; i < values.extent(0); ++i) {
      low = std::min(low, values(i, 0));
      high = std::max(high, values(i, 0));
    }
    return std::pair{low, high};
  };
  const auto [source_low, source_high] = bounds(source);
  const auto [lumped_low, lumped_high] = bounds(lumped);
  std::printf("\nsource in [%.4f, %.4f], lumped target in [%.4f, %.4f]\n",
              source_low, source_high, lumped_low, lumped_high);
  if (lumped_low < source_low || lumped_high > source_high) {
    std::fprintf(stderr, "FAILED: the lumped projection leaves the bounds\n");
    ok = false;
  }

  // ## Another target order
  //
  // The target may be of another order: onto order 0, one value per
  // triangle, the projection gives the cell averages, and preserves the 0th
  // moment, the only one order 0 reproduces.
  const auto cells = pcms::CreateLagrangeSpace(target_geometry, 0, 1, native);
  auto averages = cells->CreateFunction<Real>("u");
  pcms::CreateProjection(source_space, cells,
                         {.integration = pcms::Intersection{}})
    ->Apply(source, averages);
  const Real average_l2 = pcms::L2NormDifference(averages, exact);
  const Real average_moment = pcms::MomentError(source, averages);
  std::printf("order 0 target (Intersection): L2 error %s, 0th mom. %s\n",
              Format(average_l2).c_str(), Format(average_moment).c_str());
  if (!(average_l2 < 2e-1) || !(average_moment < MomentTolerance)) {
    std::fprintf(stderr, "FAILED: the order 0 projection\n");
    ok = false;
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
  const pcms::ScopeGuard guard(argc, argv);
  try {
    Omega_h::Library library;
    return Run(library) ? EXIT_SUCCESS : EXIT_FAILURE;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return EXIT_FAILURE;
  }
}
