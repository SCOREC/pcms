// Times the P1 interpolation between two Omega_h boxes, each partitioned in
// blocks of consecutive elements over the ranks: equal cells give the same
// partition. Not a test: run by hand, e.g.
//   mpirun -np 1 bench_distributed_transfer 2 500 700 7
// prints the median over the repetitions of the first bind on a new source
// geometry (with the search's construction), of a bind on it again, of a
// geometry bind of the target points and of their rebind in place, and of an
// Apply, each the maximum over the ranks.

#include <mpi.h>

#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <Omega_h_remotes.hpp>

#include "pcms/backends/omega_h/omega_h.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/function_spaces.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/utility/coordinate_systems/cartesian.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using pcms::LO;

namespace
{

// The n^dim box built on rank 0, migrated in blocks of consecutive elements.
Omega_h::Mesh BuildBlockBox(Omega_h::Library& library, int dim, LO n)
{
  const auto world = library.world();
  Omega_h::Mesh mesh(&library);
  if (world->rank() == 0) {
    mesh = Omega_h::build_box(library.self(), OMEGA_H_SIMPLEX, 1.0, 1.0,
                              dim == 3 ? 1.0 : 0.0, n, n, dim == 3 ? n : 0);
  }
  mesh.set_comm(world);
  LO total = mesh.nelems();
  world->bcast(total);
  const int rank = world->rank();
  const int nranks = world->size();
  const LO first =
    static_cast<LO>(static_cast<long long>(rank) * total / nranks);
  const LO count =
    static_cast<LO>(static_cast<long long>(rank + 1) * total / nranks) - first;
  Omega_h::Remotes owners(Omega_h::Write<Omega_h::I32>(count, 0),
                          Omega_h::Write<Omega_h::LO>(count, first, 1));
  mesh.migrate(owners);
  return mesh;
}

std::shared_ptr<const pcms::FunctionSpace> P1(Omega_h::Mesh& mesh)
{
  return pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(mesh,
                                  pcms::csys::CreateCartesian(mesh.dim())),
    1, 1, pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH});
}

double MaxOverRanks(double local)
{
  double global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  return global;
}

// The time of `f` on the slowest rank.
template <typename F>
double Time(const F& f)
{
  MPI_Barrier(MPI_COMM_WORLD);
  const double start = MPI_Wtime();
  f();
  Kokkos::fence();
  return MaxOverRanks(MPI_Wtime() - start);
}

double Median(std::vector<double> times)
{
  std::sort(times.begin(), times.end());
  return times[times.size() / 2];
}

} // namespace

int main(int argc, char** argv)
{
  if (argc < 4) {
    std::fprintf(stderr,
                 "usage: %s <dim> <source cells> <target cells> "
                 "[repetitions]\n",
                 argv[0]);
    return 1;
  }
  MPI_Init(&argc, &argv);
  {
    Omega_h::Library library(&argc, &argv);
    const int dim = std::atoi(argv[1]);
    const LO source_cells = std::atoi(argv[2]);
    const LO target_cells = std::atoi(argv[3]);
    const int repetitions = argc > 4 ? std::atoi(argv[4]) : 7;
    auto source_mesh = BuildBlockBox(library, dim, source_cells);
    auto target_mesh = BuildBlockBox(library, dim, target_cells);
    const auto target = P1(target_mesh);
    auto target_field = target->CreateFunction<double>("target");
    const long long points_here = target->GetLayout()->GetNumDofHolder();
    long long points = 0;
    long long max_points = 0;
    MPI_Allreduce(&points_here, &points, 1, MPI_LONG_LONG, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(&points_here, &max_points, 1, MPI_LONG_LONG, MPI_MAX,
                  MPI_COMM_WORLD);

    std::vector<double> first;
    std::vector<double> again;
    std::vector<double> bind;
    std::vector<double> rebind;
    std::vector<double> apply;
    for (int r = 0; r < repetitions; ++r) {
      const auto source = P1(source_mesh);
      auto source_field = source->CreateFunction<double>("source");
      std::unique_ptr<pcms::TransferOperator<double>> interpolator;
      first.push_back(Time([&] {
        interpolator = pcms::CreateInterpolator<double>(source, target);
      }));
      again.push_back(Time([&] {
        interpolator = pcms::CreateInterpolator<double>(source, target);
      }));
      std::shared_ptr<const pcms::BoundPoints> bound;
      bind.push_back(Time([&] {
        bound = source->GetGeometry()->Bind(
          target->GetDOFHolderCoordinates(),
          pcms::OutOfBoundsPolicy{pcms::OutOfBoundsMode::FILL});
      }));
      rebind.push_back(Time([&] {
        bound = source->GetGeometry()->Rebind(
          std::move(bound), target->GetDOFHolderCoordinates());
      }));
      for (int a = 0; a < 3; ++a) {
        apply.push_back(
          Time([&] { interpolator->Apply(source_field, target_field); }));
      }
    }
    int nranks = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank == 0) {
      std::printf(
        "%dD %d -> %d cells, %d ranks, %lld target points (max %lld "
        "per rank): first bind %.4f s, bind %.4f s, points bind %.4f s, "
        "rebind %.4f s, "
        "apply %.5f s\n",
        dim, source_cells, target_cells, nranks, points, max_points,
        Median(first), Median(again), Median(bind), Median(rebind),
        Median(apply));
    }
  }
  MPI_Finalize();
  return 0;
}
