// compare: every way PCMS transfers a field onto another mesh, side by side.
//
// README.md explains the transfers and how to read the output; main.py next
// to this file is the same program in Python.

#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/field_ops.hpp>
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

// A moment held exactly is held to round-off; below this it prints as such.
constexpr Real RoundOff = 1e-13;
constexpr Real MomentTolerance = 1e-12;

// Prints "FAILED: <what>" to stderr unless `passed`; returns `passed`.
bool Check(bool passed, const std::string& what)
{
  if (!passed) {
    std::fprintf(stderr, "FAILED: %s\n", what.c_str());
  }
  return passed;
}

using Operator = std::shared_ptr<const pcms::TransferOperator<Real>>;

// A row of the table: a transfer and what to check of its result.
struct Row
{
  std::string method;
  Operator transfer;
  // a loose bound on the L2 error
  Real l2_bound;
  // the highest degree of the moments held to round-off, -1: none
  int exact_degree;
  // whether the transfer reports `bounded`: its result stays within the
  // source's range
  bool bounded = false;
};

// The moment errors of `target` against `source`: the 0th, and the largest of
// the 1st.
std::pair<Real, Real> MomentErrors(const pcms::Function<Real>& source,
                                   const pcms::Function<Real>& target)
{
  // MomentResiduals integrates u (1, x, y) over each function's own
  // quadrature, the source's on the source mesh and the target's on the
  // target mesh, and returns the differences [monomial][component]. The
  // result owns the values: GetValues is a view of them.
  const auto result =
    pcms::MomentResiduals(source, target, pcms::Moments{.degree = 1});
  const auto residuals = result.residuals.GetValues();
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
  // build_box partitions each mesh over all ranks, the two differently; every
  // call below is collective over the ranks, and rank 0 prints the results
  // and checks them. Both spaces are Omega_h's own linear Lagrange spaces:
  // Intersection needs Omega_h meshes on both sides, and on one rank: on
  // several ranks its rows are left out.
  const auto world = library.world();
  const bool root = world->rank() == 0;
  const bool intersection = world->size() == 1;
  const auto cartesian = pcms::csys::CreateCartesian(2);
  auto source_mesh = Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0,
                                        SourceDivisions, SourceDivisions, 0);
  auto target_mesh = Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0,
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
  const auto exact_function = pcms::CreateAnalyticFunction(exact, cartesian);

  // ## Interpolation
  //
  // Each transfer is made once and kept in `rows`, with what to check of its
  // result. Making an operator does the work that depends only on the spaces:
  // it locates the points where it evaluates the source on the source's
  // geometry (the target's DOF holders for an interpolation, the integration
  // points for a projection), and a projection sets up its mass matrix and
  // its solver. Applying it, below, only evaluates the source and solves.
  std::vector<Row> rows;
  const Operator interpolation =
    pcms::CreateInterpolator<Real>(source_space, target_space);
  rows.push_back({"interpolation", interpolation, 2e-2, -1, true});

  // ## Projection with the default options
  //
  // Gauss quadrature on the target's cells and the consistent mass matrix.
  // The operator is kept: it is the control variate of a row below.
  const Operator gauss = pcms::CreateProjection(source_space, target_space);
  rows.push_back({"projection (Gauss)", gauss, 2e-2, -1});

  // ## Exact integration
  if (intersection) {
    rows.push_back(
      {"Intersection",
       pcms::CreateProjection(source_space, target_space,
                              {.integration = pcms::Intersection{}}),
       2e-2, -1});
  }

  // ## Monte Carlo integration
  //
  // MonteCarlo{n, seed} takes n uniform random points in each target cell.
  const pcms::MonteCarlo monte_carlo{Samples, Seed};
  rows.push_back(
    {"MonteCarlo, no control var.",
     pcms::CreateProjection(source_space, target_space,
                            {.integration = monte_carlo,
                             .control_variate = pcms::NoControlVariate{}}),
     1.0, -1});

  // The default control variate: the interpolation onto the target.
  rows.push_back({"MonteCarlo",
                  pcms::CreateProjection(source_space, target_space,
                                         {.integration = monte_carlo}),
                  2e-2, -1});

  // Any transfer operator onto the target space, here the Gauss projection.
  rows.push_back({"MonteCarlo, Gauss control var.",
                  pcms::CreateProjection(
                    source_space, target_space,
                    {.integration = monte_carlo, .control_variate = gauss}),
                  2e-2, -1});

  // A control variate fitted to the samples themselves.
  rows.push_back({"MonteCarlo, CrossFit",
                  pcms::CreateProjection(source_space, target_space,
                                         {.integration = monte_carlo,
                                          .control_variate = pcms::CrossFit{}}),
                  2e-1, -1});

  // The mass matrix integrated on the right-hand side's samples, with 4 and
  // with 1 sample per cell.
  rows.push_back(
    {"MonteCarlo, sampled mass",
     pcms::CreateProjection(
       source_space, target_space,
       {.integration = monte_carlo, .mass = {.integration = monte_carlo}}),
     2e-2, -1});
  const pcms::MonteCarlo one_sample{1, Seed};
  rows.push_back({"MonteCarlo 1/cell, sampled mass",
                  pcms::CreateProjection(source_space, target_space,
                                         {.integration = one_sample,
                                          .mass = {.integration = one_sample}}),
                  1.0, -1});

  // A Quadrature of one's own: points bound on the target's geometry with
  // their weights. This one is the MonteCarlo rule's.
  rows.push_back(
    {"Quadrature (MonteCarlo rule)",
     pcms::CreateProjection(source_space, target_space,
                            {.integration = pcms::CreateMonteCarloQuadrature(
                               target_geometry, Samples, Seed)}),
     2e-2, -1});

  // ## Exact moments
  //
  // CreateConstrained wraps any transfer; Moments{} asks for the moments of
  // the degree the target reproduces, here 0 and 1. It wraps the operators
  // made above, so their setup is shared: the Gauss projection and every
  // Monte Carlo row, with the same L2 bound.
  const std::vector<pcms::LinearConstraint> moments{pcms::Moments{}};
  const auto unconstrained = rows;
  for (const auto& row : unconstrained) {
    if (row.transfer == gauss || row.method.starts_with("MonteCarlo")) {
      rows.push_back({row.method + " + moments",
                      pcms::CreateConstrained(row.transfer, moments),
                      row.l2_bound, 1});
    }
  }

  // The total alone, Moments{0}, on an interpolation.
  rows.push_back({"interpolation + total",
                  pcms::CreateConstrained(interpolation, {pcms::Moments{0}}),
                  2e-2, 0});

  // ## The lumped mass matrix
  //
  // The lumped projection's properties already hold the total and `bounded`,
  // so constraining it to the total skips that stage.
  if (intersection) {
    const Operator lumped =
      pcms::CreateProjection(source_space, target_space,
                             {.integration = pcms::Intersection{},
                              .mass = {.type = pcms::MassMatrixType::Lumped}});
    rows.push_back({"Intersection, lumped",
                    pcms::CreateConstrained(lumped, {pcms::Moments{0}}), 1e-1,
                    0, true});
    rows.push_back({"Intersection, lumped + moments",
                    pcms::CreateConstrained(lumped, moments), 1e-1, 1});
  }

  // ## Another target order
  //
  // Onto order 0, one value per triangle: the cell averages.
  if (intersection) {
    const auto cells = pcms::CreateLagrangeSpace(target_geometry, 0, 1, native);
    rows.push_back(
      {"order 0, Intersection",
       pcms::CreateProjection(source_space, cells,
                              {.integration = pcms::Intersection{}}),
       2e-1, 0});
  }

  // ## Applying and measuring
  //
  // Each row applies its transfer to the source, prints the L2 error of the
  // result against the closed form, its moment errors and its range, and
  // checks them: the L2 error against a loose bound, the moments of degree
  // up to `exact_degree` (-1: none) to round-off, and, for a transfer that
  // reports `bounded`, the range within the source's. Every row measures its
  // L2 error with the same Gauss rule on the target mesh: each space has a
  // quadrature of its own, but the order 0 one is the centroid rule, where
  // cell averages are second-order accurate. MinMax gives the smallest and
  // the largest coefficient over all ranks.
  const auto quadrature = pcms::CreateGaussQuadrature(target_geometry, 2);
  const auto [source_low, source_high] = pcms::MinMax(source);
  if (root) {
    std::printf("ranks: %d\n", world->size());
    if (!intersection) {
      std::printf("left out: the Intersection rows, which need one rank\n");
    }
    std::printf("\n%-42s %9s %9s %9s %7s %7s\n", "method", "L2 error",
                "0th mom.", "1st mom.", "min", "max");
    std::printf("%-42s %9s %9s %9s %7.4f %7.4f\n", "source", "", "", "",
                source_low, source_high);
  }
  // Every check runs: `Check(...) && ok`, not `ok && Check(...)`.
  bool ok = true;
  for (const auto& [method, transfer, l2_bound, exact_degree, bounded] : rows) {
    auto target = transfer->GetTargetSpace()->CreateFunction<Real>("u");
    transfer->Apply(source, target);
    const pcms::L2Integral error_of(transfer->GetTargetSpace(),
                                    exact_function.GetSpacePtr(), quadrature);
    const Real l2 = error_of.NormDifference(target, exact_function);
    const auto [zeroth, first] = MomentErrors(source, target);
    const auto [low, high] = pcms::MinMax(target);
    if (root) {
      std::printf("%-42s %9s %9s %9s %7.4f %7.4f\n", method.c_str(),
                  Format(l2).c_str(), Format(zeroth).c_str(),
                  Format(first).c_str(), low, high);
      ok = Check(l2 < l2_bound, method + ": the L2 error") && ok;
      if (exact_degree >= 0) {
        ok = Check(zeroth < MomentTolerance, method + ": the 0th moment") && ok;
      }
      if (exact_degree >= 1) {
        ok = Check(first < MomentTolerance, method + ": the 1st moments") && ok;
      }
      ok = Check(transfer->GetProperties().bounded == bounded,
                 method + ": the bounded property") &&
           ok;
      if (bounded) {
        ok = Check(low >= source_low && high <= source_high,
                   method + ": the bounds") &&
             ok;
      }
    }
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
