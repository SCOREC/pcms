#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/coupler/coupler.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/constrained.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/scope_guard.hpp>

#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <Omega_h_owners.hpp>
#include <mpi.h>

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{

using pcms::Real;

constexpr int NumSteps = 3;

constexpr int ClientDivisions = 16;
constexpr int ServerDivisions = 24;

constexpr int NumRanks = 4;

const adios2::Params Transport{{"Streaming", "On"},
                               {"OpenTimeoutSecs", "60"},
                               {"BeginStepPollingFrequencySecs", "0.05"}};

int Quadrant(Real x, Real y)
{
  return 2 * (x >= 0.5 ? 1 : 0) + (y >= 0.5 ? 1 : 0);
}

redev::Partition QuadrantPartition()
{
  std::vector<int> ranks{0, 1, 2, 3};
  std::vector<Real> cuts{0.0, 0.5, 0.5, 0.5};
  return redev::Partition{redev::RCBPtn{2, ranks, cuts}};
}

Omega_h::Mesh ClientMeshByQuadrant(Omega_h::Library& library)
{
  const auto world = library.world();
  auto whole = Omega_h::build_box(library.self(), OMEGA_H_SIMPLEX, 1.0, 1.0,
                                  0.0, ClientDivisions, ClientDivisions, 0);
  const Omega_h::HostRead<Real> coords(whole.coords());
  const Omega_h::HostRead<Omega_h::LO> cells(whole.ask_elem_verts());
  std::vector<Omega_h::LO> mine;
  for (Omega_h::LO cell = 0; cell < whole.nelems(); ++cell) {
    Real x = 0.0;
    Real y = 0.0;
    for (int corner = 0; corner < 3; ++corner) {
      const auto vertex = cells[3 * cell + corner];
      x += coords[2 * vertex] / 3.0;
      y += coords[2 * vertex + 1] / 3.0;
    }
    if (Quadrant(x, y) == world->rank()) {
      mine.push_back(cell);
    }
  }

  Omega_h::Mesh mesh(&library);
  if (world->rank() == 0) {
    mesh = std::move(whole);
  }
  mesh.set_comm(world);
  const auto n = static_cast<Omega_h::LO>(mine.size());
  Omega_h::HostWrite<Omega_h::LO> indices(n);
  for (Omega_h::LO i = 0; i < n; ++i) {
    indices[i] = mine[i];
  }
  Omega_h::Remotes from_rank_0(Omega_h::Write<Omega_h::I32>(n, 0),
                               Omega_h::LOs(indices.write()));
  mesh.migrate(from_rank_0);

  // Cells migrate by centroid. Set vertex owners to match the coupler's
  // routing.
  const Omega_h::HostRead<Real> vertex_coords(mesh.coords());
  Omega_h::HostWrite<Omega_h::I32> owner(mesh.nverts());
  for (Omega_h::LO v = 0; v < mesh.nverts(); ++v) {
    owner[v] = Quadrant(vertex_coords[2 * v], vertex_coords[2 * v + 1]);
  }
  const Omega_h::Dist copies_to_owners(world, mesh.ask_owners(Omega_h::VERT),
                                       mesh.nverts());
  mesh.set_owners(Omega_h::VERT, Omega_h::update_ownership(
                                   copies_to_owners,
                                   Omega_h::Read<Omega_h::I32>(owner.write())));
  return mesh;
}

bool Run(Omega_h::Library& library)
{
  const auto world = library.world();
  if (world->size() != NumRanks) {
    throw std::runtime_error("the server needs " + std::to_string(NumRanks) +
                             " ranks, not " + std::to_string(world->size()));
  }
  const bool root = world->rank() == 0;

  const auto cartesian = pcms::csys::CreateCartesian(2);
  const pcms::LagrangeOptions native{.backend = pcms::LagrangeBackend::OmegaH};
  auto client_mesh = ClientMeshByQuadrant(library);
  const auto client_space = pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(client_mesh, cartesian), 1, 1,
    {.backend = pcms::LagrangeBackend::OmegaH, .layout_name = "client_mesh"});
  auto mesh = Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0,
                                 ServerDivisions, ServerDivisions, 0);
  const auto mesh_space = pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(mesh, cartesian), 1, 1, native);

  pcms::CouplerComm coupler("server", world->get_impl(), true,
                            QuadrantPartition());
  auto* app = coupler.AddApplication("coupling_distributed", "",
                                     redev::TransportType::BP4, Transport);
  const auto u = app->AddFunction(client_space->CreateFunction<Real>("u"));
  app->Setup();

  auto on_mesh = mesh_space->CreateFunction<Real>("u");
  const auto to_mesh = pcms::CreateConstrained(
    pcms::CreateProjection(client_space, mesh_space), {pcms::Moments{}});
  const auto back = pcms::CreateConstrained(
    pcms::CreateProjection(mesh_space, client_space), {pcms::Moments{}});
  const pcms::L2Integral integral(mesh_space);

  if (root) {
    std::printf("ranks: %d\n\n", world->size());
    std::printf("%4s %20s\n", "step", "integral on the mesh");
  }
  for (int step = 0; step < NumSteps; ++step) {
    app->ReceivePhase([&] { u.Receive(); });
    to_mesh->Apply(u.GetFunction(), on_mesh);
    back->Apply(on_mesh, u.GetFunction());
    app->SendPhase([&] { u.Send(); });
    const Real total = integral.Apply(on_mesh);
    if (root) {
      std::printf("%4d %20.12f\n", step, total);
    }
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
