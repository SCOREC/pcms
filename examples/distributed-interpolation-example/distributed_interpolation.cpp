// Interpolation between two Omega_h meshes partitioned over MPI ranks.
//
// The source and target meshes cover the same domain at different
// resolutions and are partitioned differently: the region a rank holds of the
// target is one another rank holds of the source, so the target points a rank
// holds lie in source elements another rank owns. The interpolation code is the
// same as for serial meshes: PCMS sees that the meshes are partitioned and
// finds and asks the owning rank of each point itself. Every rank runs every
// call below (they are collective).
//
// The second part projects a field that is not linear between the same
// meshes by Monte Carlo sampling: the integral of the field and its first
// moments (of x and y) are exact to round-off however few the samples, and
// the result does not depend on the number of ranks.
//
// Run with, e.g., mpirun -np 4 ./distributed_interpolation
#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <Omega_h_remotes.hpp>
#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/constrained.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/scope_guard.hpp>
#include <algorithm>
#include <cstdio>
#include <exception>

using namespace pcms;

namespace
{

// the function to transfer at time t: linear in space, so P1 interpolation
// reproduces it exactly
struct Source
{
  Real t;

  KOKKOS_FUNCTION Real operator()(const AnalyticPoint& x) const
  {
    return 1.0 + 2.0 * x(0) + 3.0 * x(1) + t;
  }
};

// a field P1 does not reproduce
struct Wave
{
  KOKKOS_FUNCTION Real operator()(const AnalyticPoint& x) const
  {
    return Kokkos::sin(6.0 * x(0)) * Kokkos::cos(4.0 * x(1)) + x(0) * x(1);
  }
};

// A simplex mesh of the unit square with nx x ny cells over all ranks: built
// on rank 0, then split into blocks of consecutive elements of equal size, one
// per rank.
Omega_h::Mesh BuildBox(Omega_h::Library& lib, Omega_h::LO nx, Omega_h::LO ny,
                       int shift)
{
  const auto world = lib.world();
  Omega_h::Mesh mesh(&lib);
  if (world->rank() == 0) {
    mesh =
      Omega_h::build_box(lib.self(), OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0, nx, ny, 0);
  }
  mesh.set_comm(world);
  Omega_h::LO total = mesh.nelems();
  world->bcast(total);
  const int nranks = world->size();
  const int block = (world->rank() + shift) % nranks;
  const Omega_h::LO begin = block * total / nranks;
  const Omega_h::LO end = (block + 1) * total / nranks;
  // the elements this rank will own, by their current rank (0) and index
  Omega_h::Remotes owners(Omega_h::Write<Omega_h::I32>(end - begin, 0),
                          Omega_h::Write<Omega_h::LO>(end - begin, begin, 1));
  mesh.migrate(owners);
  return mesh;
}

} // namespace

int main(int argc, char** argv)
{
  try {
    // MPI, Kokkos and PETSc (the mass solve of a projection on one rank)
    const ScopeGuard guard(argc, argv);
    Omega_h::Library lib(&argc, &argv);
    const auto world = lib.world();

    // Two meshes of the unit square, partitioned differently over all ranks.
    auto source_mesh = BuildBox(lib, 40, 40, 0);
    auto target_mesh = BuildBox(lib, 27, 33, 1);

    // Geometries and linear Lagrange spaces, exactly as in serial code; the
    // Omega_h evaluators have the transpose a projection needs.
    const auto system = csys::CreateCartesian(2);
    const LagrangeOptions options{.backend = LagrangeBackend::OmegaH};
    auto source_space = CreateLagrangeSpace(
      omega_h::CreateGeometry(source_mesh, system), 1, 1, options);
    auto target_space = CreateLagrangeSpace(
      omega_h::CreateGeometry(target_mesh, system), 1, 1, options);

    auto source = source_space->CreateFunction<Real>("source");
    auto target = target_space->CreateFunction<Real>("target");

    // Once: finds the source element and owning rank of each target DOF
    // holder, and plans the exchange of their values.
    const auto interpolator =
      CreateInterpolator<Real>(source_space, target_space);

    // Once: the function to transfer, whose time each step updates, the
    // interpolator that sets the source to it and the target's L2 error.
    const auto f_space = CreateAnalyticSpace(system);
    auto f = f_space->CreateFunction(Source{0.0});
    const auto set_source = CreateInterpolator<Real>(f_space, source_space);
    const L2Integral error_of(target_space, f_space);

    // Every step: new source values, then Apply, which only evaluates and
    // exchanges values along the plan made above.
    constexpr int num_steps = 10;
    Real error = 0.0;
    for (int step = 0; step < num_steps; ++step) {
      AnalyticFunctor<Source>(f).t = 0.1 * step;
      set_source->Apply(f, source);
      interpolator->Apply(source, target);
      error = std::max(error, error_of.NormDifference(target, f));
    }
    if (world->rank() == 0) {
      std::printf("interpolated on %d ranks: L2 |target - f| = %.2e\n",
                  world->size(), error);
    }

    // Exact moments: a Monte Carlo projection, 4 samples per target cell,
    // with the control variate, constrained to the moments of the target's
    // order (the integrals of u, x u and y u) taken from the source's own
    // quadrature.
    const auto wave_space = CreateAnalyticSpace(system);
    Interpolate(wave_space->CreateFunction("wave", Wave{}), source);
    const auto projection = CreateConstrained(
      CreateProjection(source_space, target_space,
                       {.integration = MonteCarlo{.samples_per_cell = 4}}),
      {Moments{}});
    projection->Apply(source, target);
    const Real moments = MomentError(source, target);
    const Real total = L2Integral(source_space).Apply(source);
    if (world->rank() == 0) {
      std::printf("projected on %d ranks: moment error %.2e of the integral "
                  "%.6f\n",
                  world->size(), moments, total);
    }
    return error < 1e-10 && moments < 1e-12 ? 0 : 1;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
}
