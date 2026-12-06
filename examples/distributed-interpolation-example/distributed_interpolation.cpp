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
// Run with, e.g., mpirun -np 4 ./distributed_interpolation
#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <Omega_h_remotes.hpp>
#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <cmath>
#include <cstdio>
#include <exception>

using namespace pcms;
using DeviceView = Kokkos::View<Real**, DeviceMemorySpace>;
using HostView = Kokkos::View<Real**, HostMemorySpace>;

namespace
{

// the function to transfer at time t: linear in space, so P1 interpolation
// reproduces it exactly
Real F(Real x, Real y, Real t)
{
  return 1.0 + 2.0 * x + 3.0 * y + t;
}

// The DOF holder coordinates of `field` on the host.
HostView DOFHolderCoordinates(const Field<Real>& field)
{
  const auto coords = field.GetLayout().GetDOFHolderCoordinates().GetValues();
  DeviceView dev("coords", coords.extent(0), coords.extent(1));
  ConvertMismatchLayoutView2D(dev, coords);
  HostView host("coords_host", coords.extent(0), coords.extent(1));
  DeepCopyMismatchLayouts(host, dev);
  return host;
}

// Sets F at time t at the DOF holders of `field`.
void SetF(Function<Real>& field, Real t)
{
  const auto x = DOFHolderCoordinates(field);
  HostView values("values", x.extent(0), 1);
  for (size_t i = 0; i < x.extent(0); ++i) {
    values(i, 0) = F(x(i, 0), x(i, 1), t);
  }
  field.SetDOFHolderDataHost(ValueView<const Real, HostMemorySpace>(
    field.GetData().GetValueBasis(), MakeConstRank2View(values)));
  // the copies other ranks hold of these values
  field.Synchronize();
}

// Max over this rank's DOF holders of |field - F| at time t.
Real MaxError(const Field<Real>& field, Real t)
{
  const auto x = DOFHolderCoordinates(field);
  const auto v = field.GetDOFHolderDataHost().GetValues();
  Real error = 0.0;
  for (size_t i = 0; i < x.extent(0); ++i) {
    error = std::fmax(error, std::fabs(v(i, 0) - F(x(i, 0), x(i, 1), t)));
  }
  return error;
}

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
    Omega_h::Library lib(&argc, &argv);
    const auto world = lib.world();

    // Two meshes of the unit square, partitioned differently over all ranks.
    auto source_mesh = BuildBox(lib, 40, 40, 0);
    auto target_mesh = BuildBox(lib, 27, 33, 1);

    // Geometries and linear Lagrange spaces, exactly as in serial code.
    const auto system = csys::CreateCartesian(2);
    auto source_space =
      CreateLagrangeSpace(omega_h::CreateGeometry(source_mesh, system), 1, 1);
    auto target_space =
      CreateLagrangeSpace(omega_h::CreateGeometry(target_mesh, system), 1, 1);

    auto source = source_space->CreateFunction<Real>("source");
    auto target = target_space->CreateFunction<Real>("target");

    // Once: finds the source element and owning rank of each target DOF
    // holder, and plans the exchange of their values.
    const auto interpolator =
      CreateInterpolator<Real>(source_space, target_space);

    // Every step: new source values, then Apply, which only evaluates and
    // exchanges values along the plan made above.
    constexpr int num_steps = 10;
    Real error = 0.0;
    for (int step = 0; step < num_steps; ++step) {
      const Real t = 0.1 * step;
      SetF(source, t);
      interpolator->Apply(source, target);
      error = std::fmax(
        error, world->allreduce(MaxError(target, t), Omega_h_Op::OMEGA_H_MAX));
    }
    if (world->rank() == 0) {
      std::printf("interpolated on %d ranks: max |target - f| = %.2e\n",
                  world->size(), error);
    }
    return error < 1e-10 ? 0 : 1;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
}
