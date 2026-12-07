// coupling/distributed, the server: on 4 ranks, projects the client's field
// onto a mesh of its own and back, keeping its moments.
//
// The server decides how the exchanged values are distributed over its
// ranks: a redev partition of the square into four quadrants, one per rank.
// The client's rank that owns a vertex sends its value to the rank of the
// vertex's quadrant. The server holds a copy of the client's mesh, built the
// same way, so that it has the client's function u: partitioned by the same
// quadrants, each rank owning the vertices of its own. Transfers take u like
// any other function, so the server builds two operators once:
//
//   - a Galerkin (L2) projection from the client's mesh onto its own mesh,
//     a finer one partitioned differently;
//   - a projection from its mesh back onto the client's.
//
// Both keep the moments of their source, the integrals of u, x u and y u, to
// round-off. Each step the server receives u, projects it onto its mesh and
// back into u, and sends u to the client, which checks the result.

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
#include <utility>
#include <vector>

namespace
{

using pcms::Real;

// the number of exchanges; the client runs as many
constexpr int NumSteps = 3;

// cells per side of the client's mesh (the client's own number) and of the
// server's
constexpr int ClientDivisions = 16;
constexpr int ServerDivisions = 24;

// the server's ranks, one per quadrant of the square
constexpr int NumRanks = 4;

// the client's transport parameters
const adios2::Params Transport{{"Streaming", "On"},
                               {"OpenTimeoutSecs", "60"},
                               {"BeginStepPollingFrequencySecs", "0.05"}};

// ## The partition of the exchange
//
// The quadrant of (x, y), split at 1/2: the server rank its values go to.
// redev's recursive coordinate bisection says the same: a cut at x = 1/2,
// then at y = 1/2 on either side, the leaves ranks 0 to 3 from left to right;
// a point on a cut goes to its upper side.
int Quadrant(Real x, Real y)
{
  return 2 * (x >= 0.5 ? 1 : 0) + (y >= 0.5 ? 1 : 0);
}

redev::Partition QuadrantPartition()
{
  std::vector<int> ranks{0, 1, 2, 3};
  // the cut of each tree node, breadth first from index 1
  std::vector<Real> cuts{0.0, 0.5, 0.5, 0.5};
  return redev::Partition{redev::RCBPtn{2, ranks, cuts}};
}

// ## The client's mesh, partitioned by quadrant
//
// The coupler matches the vertices the client sends to those each server
// rank owns, by their global ids, so the server's copy of the client's mesh
// must own on each rank exactly the vertices of its quadrant. build_box
// numbers the vertices the same way on the client and here. Each rank holds
// the cells whose centroid is in its quadrant, and owns the vertices in it:
// every vertex is a corner of such a cell, since the cuts lie on the lines
// of the mesh.
Omega_h::Mesh ClientMeshByQuadrant(Omega_h::Library& library)
{
  const auto world = library.world();
  // the whole mesh, on every rank, to pick the cells of this rank's quadrant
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

  // Rank 0's copy is partitioned: each rank takes its cells from it.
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

  // Each vertex is owned by the rank of its quadrant.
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

void Run(Omega_h::Library& library)
{
  const auto world = library.world();
  if (world->size() != NumRanks) {
    throw std::runtime_error("the server runs on 4 ranks");
  }
  const bool root = world->rank() == 0;

  // ## The client's function and the server's mesh
  //
  // The copy of the client's space has the client's layout name; the
  // server's own mesh is finer and partitioned by build_box, otherwise than
  // by quadrant.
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

  // ## Accepting the client
  //
  // The server's CouplerComm takes the partition of the exchange. The
  // server adds u too, on its copy of the client's space: Setup checks that
  // it is the client's.
  pcms::CouplerComm coupler("server", world->get_impl(), true,
                            QuadrantPartition());
  auto* app = coupler.AddApplication("coupling_distributed", "",
                                     redev::TransportType::BP4, Transport);
  const auto u = app->AddFunction(client_space->CreateFunction<Real>("u"));
  app->Setup();

  // ## The operators, once
  auto on_mesh = mesh_space->CreateFunction<Real>("u");
  const auto to_mesh = pcms::CreateConstrained(
    pcms::CreateProjection(client_space, mesh_space), {pcms::Moments{}});
  const auto back = pcms::CreateConstrained(
    pcms::CreateProjection(mesh_space, client_space), {pcms::Moments{}});
  const pcms::L2Integral integral(mesh_space);

  // ## The exchange loop
  //
  // The projections keep the integral: the one printed on the server's mesh
  // is the one the client sent.
  if (root) {
    std::printf("server on %d ranks\n", world->size());
  }
  for (int step = 0; step < NumSteps; ++step) {
    app->ReceivePhase([&] { u.Receive(); });
    to_mesh->Apply(u.GetFunction(), on_mesh);
    back->Apply(on_mesh, u.GetFunction());
    app->SendPhase([&] { u.Send(); });
    const Real total = integral.Apply(on_mesh);
    if (root) {
      std::printf("step %d: the integral of u on the server's mesh is %.12f\n",
                  step, total);
    }
  }
}

} // namespace

int main(int argc, char** argv)
{
  const pcms::ScopeGuard guard(argc, argv);
  try {
    Omega_h::Library library;
    Run(library);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "server error: %s\n", e.what());
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
