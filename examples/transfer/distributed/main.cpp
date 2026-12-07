// distributed: transfers between two meshes partitioned over several MPI
// ranks.
//
// The source and the target are triangle meshes of the unit square at
// different resolutions, each partitioned over all ranks, and differently:
// the target is turned half a turn, so that the part of the square a rank
// holds of the target lies mostly in source cells other ranks own. The
// transfer code is the same as for serial meshes: PCMS sees that the meshes
// are partitioned, and finds and asks the rank that owns each point itself.
// Every call below is collective over the ranks.
//
// The program interpolates a field that changes in time, with the operators
// built once, and projects a field P1 does not reproduce with exact moments.
// The results are the same, to round-off, on any number of ranks: run it on
// 1 and on 4 and compare. main.py next to this file is the same program in
// Python.
//
//   mpiexec -n 4 ./transfer_distributed

#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/field/preserve.hpp>
#include <pcms/transfer/constrained.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/scope_guard.hpp>

#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_for.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>

namespace
{

using pcms::Real;

// cells per side of the source and the target meshes
constexpr int SourceDivisions = 40;
constexpr int TargetDivisionsX = 27;
constexpr int TargetDivisionsY = 33;

// the time loop of the interpolation
constexpr int NumSteps = 10;
constexpr Real TimeStep = 0.1;

// Interpolation reproduces a linear field, and the projection the moments,
// to round-off; below this a value prints as such.
constexpr Real RoundOff = 1e-13;
constexpr Real MomentTolerance = 1e-12;
// a loose bound on the L2 error of the projection of the wave
constexpr Real ProjectionTolerance = 5e-3;

// ## The closed forms
//
// A field linear in space, which P1 interpolation reproduces exactly, with
// the time as a member that AnalyticFunctor changes between steps; and a
// wave P1 does not reproduce.
struct Linear
{
  Real t;
  KOKKOS_FUNCTION Real operator()(const pcms::AnalyticPoint& x) const
  {
    return 1.0 + 2.0 * x(0) + 3.0 * x(1) + t;
  }
};

struct Wave
{
  KOKKOS_FUNCTION Real operator()(const pcms::AnalyticPoint& x) const
  {
    return Kokkos::sin(6.0 * x(0)) * Kokkos::cos(4.0 * x(1)) + x(0) * x(1);
  }
};

std::string Format(Real value)
{
  if (value < RoundOff) {
    return "< 1e-13";
  }
  char text[16];
  std::snprintf(text, sizeof(text), "%.2e", value);
  return text;
}

// Turns a mesh of the unit square half a turn about its centre, (x, y) to
// (1 - x, 1 - y): the square stays, its partition turns.
void TurnHalf(Omega_h::Mesh& mesh)
{
  const auto coords = mesh.coords();
  Omega_h::Write<Real> turned(coords.size());
  Omega_h::parallel_for(
    coords.size(), OMEGA_H_LAMBDA(int i) { turned[i] = 1.0 - coords[i]; });
  mesh.set_coords(turned);
}

bool Run(Omega_h::Library& library)
{
  const auto world = library.world();
  const bool root = world->rank() == 0;

  // ## Two meshes, partitioned differently
  //
  // build_box on the world communicator partitions a mesh over all ranks
  // (Omega_h's recursive inertial bisection). The meshes may come from
  // anywhere, partitioned any way; PCMS needs them on the same ranks.
  auto source_mesh = Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0,
                                        SourceDivisions, SourceDivisions, 0);
  auto target_mesh = Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0,
                                        TargetDivisionsX, TargetDivisionsY, 0);
  TurnHalf(target_mesh);

  // ## The spaces, as in serial code
  //
  // Omega_h's own linear Lagrange spaces: a projection needs the transpose
  // of the target's evaluation, which they have.
  const auto cartesian = pcms::csys::CreateCartesian(2);
  const pcms::LagrangeOptions native{.backend = pcms::LagrangeBackend::OmegaH};
  const auto source_space = pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(source_mesh, cartesian), 1, 1, native);
  const auto target_space = pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(target_mesh, cartesian), 1, 1, native);
  auto source = source_space->CreateFunction<Real>("u");
  auto target = target_space->CreateFunction<Real>("u");

  if (root) {
    std::printf("on %d rank(s)\n", world->size());
  }

  // ## Interpolation in a time loop
  //
  // Creating the interpolator finds, once, the source cell and the owning
  // rank of each target DOF holder, and plans the exchange of their values;
  // each step only evaluates and exchanges along that plan. The operator
  // that sets the source from the closed form and the integral of the error
  // are made once too.
  const auto closed_forms = pcms::CreateAnalyticSpace(cartesian);
  auto linear = closed_forms->CreateFunction("linear", Linear{0.0});
  const auto set_source =
    pcms::CreateInterpolator<Real>(closed_forms, source_space);
  const auto interpolator =
    pcms::CreateInterpolator<Real>(source_space, target_space);
  const pcms::L2Integral error_of(target_space, closed_forms);

  Real interpolation_error = 0.0;
  for (int step = 0; step < NumSteps; ++step) {
    pcms::AnalyticFunctor<Linear>(linear).t = step * TimeStep;
    set_source->Apply(linear, source);
    interpolator->Apply(source, target);
    interpolation_error =
      std::max(interpolation_error, error_of.NormDifference(target, linear));
  }
  if (root) {
    std::printf("interpolation, %d steps: L2 error %s\n", NumSteps,
                Format(interpolation_error).c_str());
  }

  // ## Projection with exact moments
  //
  // The same calls as in serial: a projection, constrained to the source's
  // moments, the integrals of u, x u and y u, which then hold to round-off.
  // MomentError compares them, each by the quadrature of its own mesh.
  const auto wave = closed_forms->CreateFunction("wave", Wave{});
  pcms::Interpolate(wave, source);
  const auto projection = pcms::CreateConstrained(
    pcms::CreateProjection(source_space, target_space), {pcms::Moments{}});
  projection->Apply(source, target);
  const Real projection_error = pcms::L2NormDifference(target, wave);
  const Real moment_error = pcms::MomentError(source, target);
  const Real integral = pcms::L2Integral(target_space).Apply(target);
  if (root) {
    std::printf("projection: L2 error %.6e, moment error %s\n",
                projection_error, Format(moment_error).c_str());
    std::printf("integral of the projection: %.12f\n", integral);
  }

  bool ok = true;
  if (!(interpolation_error < RoundOff)) {
    std::fprintf(stderr, "FAILED: the interpolation is not exact\n");
    ok = false;
  }
  if (!(projection_error < ProjectionTolerance) ||
      !(moment_error < MomentTolerance)) {
    std::fprintf(stderr, "FAILED: the projection's error or moments\n");
    ok = false;
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
  // MPI, Kokkos and PETSc
  const pcms::ScopeGuard guard(argc, argv);
  try {
    Omega_h::Library library;
    return Run(library) ? EXIT_SUCCESS : EXIT_FAILURE;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return EXIT_FAILURE;
  }
}
