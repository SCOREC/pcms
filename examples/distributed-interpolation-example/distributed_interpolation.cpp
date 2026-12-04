// Interpolation between two Omega_h meshes partitioned over MPI ranks.
//
// The source and target meshes cover the same domain at different
// resolutions, and Omega_h partitions each on its own, so the target points a
// rank holds generally lie in source elements another rank owns. The code is
// the same as for serial meshes: PCMS sees that the meshes are partitioned and
// finds and asks the owning rank of each point itself. Every rank runs every
// call below (they are collective).
//
// Run with, e.g., mpirun -np 4 ./distributed_interpolation
#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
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

// the function to transfer: linear, so P1 interpolation reproduces it exactly
Real F(Real x, Real y)
{
  return 1.0 + 2.0 * x + 3.0 * y;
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

// Sets F at the DOF holders of `field`.
void SetF(Function<Real>& field)
{
  const auto x = DOFHolderCoordinates(field);
  HostView values("values", x.extent(0), 1);
  for (size_t i = 0; i < x.extent(0); ++i) {
    values(i, 0) = F(x(i, 0), x(i, 1));
  }
  field.SetDOFHolderDataHost(ValueView<const Real, HostMemorySpace>(
    field.GetData().GetValueBasis(), MakeConstRank2View(values)));
}

// Max over this rank's DOF holders of |field - F|.
Real MaxError(const Field<Real>& field)
{
  const auto x = DOFHolderCoordinates(field);
  const auto v = field.GetDOFHolderDataHost().GetValues();
  Real error = 0.0;
  for (size_t i = 0; i < x.extent(0); ++i) {
    error = std::fmax(error, std::fabs(v(i, 0) - F(x(i, 0), x(i, 1))));
  }
  return error;
}

} // namespace

int main(int argc, char** argv)
{
  try {
    Omega_h::Library lib(&argc, &argv);
    const auto world = lib.world();

    // Two meshes of the unit square, partitioned over all ranks.
    auto source_mesh =
      Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0, 40, 40, 0);
    auto target_mesh =
      Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0, 27, 33, 0);

    // Geometries and linear Lagrange spaces, exactly as in serial code.
    const auto system = csys::CreateCartesian(2);
    auto source_space =
      CreateLagrangeSpace(omega_h::CreateGeometry(source_mesh, system), 1, 1);
    auto target_space =
      CreateLagrangeSpace(omega_h::CreateGeometry(target_mesh, system), 1, 1);

    auto source = source_space->CreateFunction<Real>("source");
    auto target = target_space->CreateFunction<Real>("target");
    SetF(source);

    // Finds the source element and owning rank of each target DOF holder
    // once; Apply can then be called again whenever the source values change.
    const auto interpolator =
      CreateInterpolator<Real>(source_space, target_space);
    interpolator->Apply(source, target);

    const Real error =
      world->allreduce(MaxError(target), Omega_h_Op::OMEGA_H_MAX);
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
