// client-server, the server: carries the client's field onto a mesh of its
// own and projects it back.
//
// README.md explains the two programs and their output; client.cpp next to
// this file is the client.

#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/coupler/coupler.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/scope_guard.hpp>

#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <mpi.h>

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <vector>

namespace
{

using pcms::Real;

// the number of exchanges; the client runs as many
constexpr int NumSteps = 3;

// the client's transport parameters
const adios2::Params Transport{{"Streaming", "On"},
                               {"OpenTimeoutSecs", "60"},
                               {"BeginStepPollingFrequencySecs", "0.05"}};

bool Run(Omega_h::Library& library)
{
  // ## The server's mesh
  //
  // A mesh of triangles over the client's square, finer than the client's
  // grid and not aligned with it.
  auto mesh = Omega_h::build_box(library.world(), OMEGA_H_SIMPLEX, 1.0, 1.0,
                                 0.0, 12, 12, 0);
  const auto mesh_space = pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(mesh, pcms::csys::CreateCartesian(2)), 1, 1);

  // ## Accepting the client
  //
  // The server's CouplerComm decides how the exchanged data is partitioned
  // over its ranks (a redev partition): with one rank, all of it goes to
  // rank 0.
  std::vector<int> ranks{0};
  std::vector<Real> cuts{0.0};
  pcms::CouplerComm coupler("server", MPI_COMM_WORLD, true,
                            redev::Partition{redev::RCBPtn{2, ranks, cuts}});
  auto* app = coupler.AddApplication("client_server", "",
                                     redev::TransportType::BP4, Transport);
  app->Setup();

  // ## The mirror of u and the operators
  //
  // The server added no function u itself, so Setup rebuilt it from the
  // client's description; GetFunctionHandle reaches it by name.
  const auto u = app->GetFunctionHandle<Real>("u");
  auto on_mesh = mesh_space->CreateFunction<Real>("u");
  const auto to_mesh =
    pcms::CreateInterpolator<Real>(u.GetSpacePtr(), mesh_space);
  const auto back = pcms::CreateProjection(mesh_space, u.GetSpacePtr());
  const pcms::L2Integral integral(mesh_space);

  // ## The exchange loop
  //
  // Each step receives u, interpolates it onto the mesh, projects the mesh
  // field back into u and sends u to the client, which checks it.
  std::printf("%4s %20s\n", "step", "integral on the mesh");
  for (int step = 0; step < NumSteps; ++step) {
    app->ReceivePhase([&] { u.Receive(); });
    to_mesh->Apply(u.GetFunction(), on_mesh);
    back->Apply(on_mesh, u.GetFunction());
    app->SendPhase([&] { u.Send(); });
    std::printf("%4d %20.6f\n", step, integral.Apply(on_mesh));
  }
  return true;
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
