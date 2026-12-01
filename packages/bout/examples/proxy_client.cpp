// Stands in for BOUT_Connect: sends a BOUT++ pressure on a grid to the server
// and receives it back, three times.
// usage: mpirun -n 1 bout_server & mpirun -n 1 bout_proxy_client
// grid_arrays.txt
#include "proxy_pressure.hpp"
#include <pcms/bout/grid.hpp>
#include <pcms/coupler/coupler.hpp>
#include <pcms/field/units.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/utility/scope_guard.hpp>
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>

namespace
{

using pcms::Real;

constexpr int Nz = 16;
constexpr int Zperiod = 15;
constexpr int Steps = 3;

int Run(const char* path, MPI_Comm comm)
{
  const auto file = pcms::bout::ReadGridArrays(path, Nz, Zperiod);
  const auto bout = pcms::bout::MakeSpace(file.grid, "bout_p");
  auto p = ProxyPressure(file.grid);

  pcms::CouplerComm coupler("proxy_client", comm, false, {});
  auto* app = coupler.AddApplication("elm_pb");
  const auto handle = app->AddFunction(
    bout.space->CreateFunction<Real>("P", {.units = pcms::Units::Parse("Pa")}));
  app->Setup();

  const pcms::L2Integral integral(bout.space);
  Real worst = 0;
  for (int step = 0; step < Steps; ++step) {
    auto& function = handle.GetFunction();
    pcms::bout::CopyIn(p, bout, function);
    const Real sent = integral.Apply(function);
    app->SendPhase([&] { handle.Send(); });
    app->ReceivePhase([&] { handle.Receive(); });
    pcms::bout::CopyOut(function, bout, p);
    const Real change = std::abs(integral.Apply(function) - sent) / sent;
    worst = std::max(worst, change);
    std::printf("step %d: L2 norm of P %.9e Pa m^1.5, integral changed by "
                "%.3e relative\n",
                step, integral.Norm(function), change);
  }
  return worst <= 1e-12 ? EXIT_SUCCESS : EXIT_FAILURE;
}

} // namespace

int main(int argc, char** argv)
{
  const pcms::ScopeGuard guard(argc, argv);
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s grid_arrays.txt\n", argv[0]);
    return EXIT_FAILURE;
  }
  try {
    return Run(argv[1], MPI_COMM_WORLD);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "proxy_client: %s\n", e.what());
    return EXIT_FAILURE;
  }
}
