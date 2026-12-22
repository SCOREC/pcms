// A conservative transfer through the coupler: a client sends a linear field
// to a server of several ranks, which projects it, by the intersection of the
// meshes, onto a finer mesh of its own partitioned differently.

#include <Omega_h_build.hpp>
#include <Omega_h_class.hpp>
#include <Omega_h_file.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>

#include "pcms/backends/omega_h/omega_h.hpp"
#include "pcms/coupler/coupler.hpp"
#include "pcms/pcms.hpp"
#include "pcms/transfer/l2_inner_product.hpp"
#include "test_support.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>

namespace ts = test_support;
using pcms::Real;

namespace
{

constexpr const char* AppName = "intersection";
constexpr const char* LayoutName = "source";

void Require(bool condition, const char* what)
{
  if (!condition) {
    std::fprintf(stderr, "FAILED: %s\n", what);
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
}

// a linear field: reproduced by P1 interpolation and projection
KOKKOS_INLINE_FUNCTION Real Linear(Real x, Real y)
{
  return 1.0 + 0.5 * x - 0.25 * y;
}

std::shared_ptr<const pcms::FunctionSpace> P1(Omega_h::Mesh& mesh,
                                              const char* layout_name)
{
  return pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(mesh, pcms::detail::DeferredCartesian()), 1,
    1,
    pcms::LagrangeOptions{.backend = pcms::LagrangeBackend::OmegaH,
                          .layout_name = layout_name});
}

void Fill(pcms::Function<Real>& u)
{
  pcms::Interpolate(
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return Linear(x(0), x(1)); },
    u);
}

// The triangle mesh in `mesh_file` with each triangle split into four at the
// middles of its edges, so over the same domain, balanced over the ranks.
Omega_h::Mesh ReadRefined(Omega_h::Library& library,
                          const std::string& mesh_file)
{
  Omega_h::Mesh fine(&library);
  if (library.world()->rank() == 0) {
    auto mesh = Omega_h::binary::read(mesh_file, library.self());
    const Omega_h::HostRead<Omega_h::Real> coords(mesh.coords());
    const Omega_h::HostRead<Omega_h::LO> elem_verts(mesh.ask_elem_verts());
    const Omega_h::HostRead<Omega_h::LO> elem_edges(
      mesh.ask_down(Omega_h::FACE, Omega_h::EDGE).ab2b);
    const Omega_h::HostRead<Omega_h::LO> edge_verts(
      mesh.ask_verts_of(Omega_h::EDGE));
    // the vertices, then the middle of each edge
    const auto nverts = mesh.nverts();
    Omega_h::HostWrite<Omega_h::Real> fine_coords(2 * (nverts + mesh.nedges()));
    for (int i = 0; i < 2 * nverts; ++i) {
      fine_coords[i] = coords[i];
    }
    for (int e = 0; e < mesh.nedges(); ++e) {
      for (int d = 0; d < 2; ++d) {
        fine_coords[2 * (nverts + e) + d] =
          0.5 * (coords[2 * edge_verts[2 * e] + d] +
                 coords[2 * edge_verts[2 * e + 1] + d]);
      }
    }
    // Omega_h's triangle edges are (0, 1), (1, 2) and (2, 0)
    Omega_h::HostWrite<Omega_h::LO> fine_verts(12 * mesh.nelems());
    for (int t = 0; t < mesh.nelems(); ++t) {
      const auto* v = &elem_verts[3 * t];
      const auto* e = &elem_edges[3 * t];
      const int m01 = nverts + e[0];
      const int m12 = nverts + e[1];
      const int m20 = nverts + e[2];
      const int split[12] = {v[0], m01, m20,  m01, v[1], m12,
                             m20,  m12, v[2], m01, m12,  m20};
      for (int k = 0; k < 12; ++k) {
        fine_verts[12 * t + k] = split[k];
      }
    }
    Omega_h::build_from_elems_and_coords(&fine, OMEGA_H_SIMPLEX, 2,
                                         Omega_h::LOs(fine_verts.write()),
                                         Omega_h::Reals(fine_coords.write()));
    Omega_h::classify_elements(&fine);
    Omega_h::finalize_classification(&fine);
  }
  fine.set_comm(library.world());
  fine.balance();
  return fine;
}

void Client(Omega_h::Library& library, const std::string& mesh_file)
{
  Omega_h::Mesh mesh = Omega_h::binary::read(mesh_file, library.world());
  pcms::CouplerComm coupler("intersection_client", MPI_COMM_WORLD, false,
                            redev::Partition{});
  auto* app = coupler.AddApplication(AppName);
  auto u = P1(mesh, LayoutName)->CreateFunction<Real>("u");
  Fill(u);
  auto handle = app->AddField(std::move(u));
  app->Setup();
  app->SendPhase([&]() { handle.Send(); });
}

void Server(Omega_h::Library& library, const std::string& mesh_file,
            const std::string& cpn_file)
{
  // the source: partitioned as the coupler routes the client's values
  Omega_h::Mesh source_mesh = Omega_h::binary::read(mesh_file, library.world());
  auto partition =
    ts::setupServerPartitionByVertexOwners(source_mesh, cpn_file);
  pcms::CouplerComm coupler("intersection_server", MPI_COMM_WORLD, true,
                            redev::Partition{partition});
  auto* app = coupler.AddApplication(AppName);
  const auto source_space = P1(source_mesh, LayoutName);
  auto handle = app->AddField(source_space->CreateFunction<Real>("u"));
  app->Setup();
  app->ReceivePhase([&]() { handle.Receive(); });
  const auto& u = handle.GetField();

  auto expected_source = source_space->CreateFunction<Real>();
  Fill(expected_source);
  const pcms::L2Integral source_integral(source_space);
  Require(source_integral.NormDifference(u, expected_source) < 1.0e-10,
          "the server did not receive the client's field");

  // the target: a finer mesh of the same domain, partitioned by Omega_h
  Omega_h::Mesh target_mesh = ReadRefined(library, mesh_file);
  Require(target_mesh.nglobal_ents(2) == 4 * source_mesh.nglobal_ents(2),
          "the target does not have four triangles per source triangle");
  const auto target_space = P1(target_mesh, "target");
  auto projected = target_space->CreateFunction<Real>("projected");
  pcms::CreateProjection(source_space, target_space,
                         {.integration = pcms::Intersection{}})
    ->Apply(u, projected);

  auto expected_target = target_space->CreateFunction<Real>();
  Fill(expected_target);
  const pcms::L2Integral target_integral(target_space);
  Require(target_integral.NormDifference(projected, expected_target) < 1.0e-8,
          "the intersection projection on the server does not reproduce the "
          "linear field");
  const Real before = source_integral.Apply(u);
  const Real after = target_integral.Apply(projected);
  Require(std::fabs(after - before) <= 1.0e-10 * std::fabs(before),
          "the intersection projection on the server does not keep the "
          "integral");
  if (library.world()->rank() == 0) {
    std::fprintf(stderr, "coupler intersection test passed on %d ranks\n",
                 library.world()->size());
  }
}

} // namespace

int main(int argc, char** argv)
{
  try {
    Omega_h::Library library(&argc, &argv);
    if (argc != 4) {
      std::fprintf(
        stderr, "Usage: %s <server|client> <mesh.osh> <server.cpn>\n", argv[0]);
      return EXIT_FAILURE;
    }
    const std::string role = argv[1];
    if (role == "server") {
      Server(library, argv[2], argv[3]);
    } else {
      Client(library, argv[2]);
    }
    return EXIT_SUCCESS;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "exception: %s\n", e.what());
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  return EXIT_FAILURE;
}
