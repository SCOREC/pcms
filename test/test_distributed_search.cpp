// Distributed point search, layer by layer.
//
// 1. The routing table (`CandidateRankTable`): the global search grid is the
//    same on every rank, and a point inside an element a rank owns always
//    lists that rank as a candidate.
// 2. The local pass (`LocateOwnedElements`): a rank answers only for elements
//    it owns, never for ghosts.
// 3. The full search (`OwnerRouting::Locate`, and `LocateOwners` of the
//    distributed geometry built on it): every point is attributed to its
//    owning rank and element, including points that had to be routed, and
//    repeating a batch gives the same answer.
#include "distributed_test_utils.hpp"

#include "pcms/backends/omega_h/distributed_omega_h_geometry.hpp"
#include "pcms/backends/omega_h/omega_h.hpp"
#include "pcms/geometry/owner_routing.hpp"
#include "pcms/utility/coordinate_systems/cartesian.hpp"
#include "pcms/utility/detail/uniform_grid.hpp"

#include <Omega_h_array_ops.hpp>
#include <Omega_h_bbox.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

using distributed_test::require;
using distributed_test::require_same_on_all_ranks;
using distributed_test::require_same_real_on_all_ranks;
using pcms::LO;
using pcms::Real;

namespace
{

using pcms::omega_h::OmegaHGeometry;
template <int Dim>
using Routing = pcms::detail::OwnerRouting<Dim>;

// The routing of `geometry`'s mesh, as its distributed geometry builds it.
// Collective.
template <int Dim>
Routing<Dim> MakeRouting(const OmegaHGeometry& geometry, LO divisions = 0)
{
  return Routing<Dim>(geometry.GetMesh().comm()->get_impl(),
                      pcms::omega_h::detail::PartitionOf(geometry), divisions);
}

// The owners of `points` through `routing`, each rank answering with the
// elements it owns. Collective.
template <int Dim>
std::vector<pcms::PointOwner> LocateWith(
  const Routing<Dim>& routing, const OmegaHGeometry& geometry,
  Kokkos::View<const Real**, pcms::DeviceMemorySpace> points)
{
  const auto owned =
    [&](Kokkos::View<const Real**, pcms::DeviceMemorySpace> p) {
      return pcms::omega_h::detail::LocateOwnedElements(geometry, p);
    };
  return routing.Locate(points, owned(points), owned);
}

// `interleaved` (`dim` values per point) as one row per point.
Kokkos::View<Real**> ToPoints(const std::vector<Real>& interleaved, int dim)
{
  const auto n = interleaved.size() / static_cast<size_t>(dim);
  Kokkos::View<Real**> points("points", n, dim);
  auto points_h = Kokkos::create_mirror_view(points);
  for (size_t i = 0; i < n; ++i) {
    for (int d = 0; d < dim; ++d) {
      points_h(i, d) = interleaved[i * static_cast<size_t>(dim) + d];
    }
  }
  Kokkos::deep_copy(points, points_h);
  return points;
}

// ---- 1. routing table ----

// Points of a simplex on a barycentric lattice of denominator `denom`.
//
// Enumerating barycentric weights covers every vertex, every edge and face
// interior point, and the interior, in one sweep, which is what the routing
// guarantee has to hold for.
template <int Dim>
std::vector<std::array<Real, Dim>> SimplexSamples(
  const std::array<std::array<Real, Dim>, Dim + 1>& vertices, int denom)
{
  std::vector<std::array<Real, Dim>> samples;
  std::array<int, Dim + 1> weight{};
  while (true) {
    int head_sum = 0;
    for (int v = 0; v < Dim; ++v) {
      head_sum += weight[v];
    }
    if (head_sum <= denom) {
      weight[Dim] = denom - head_sum;
      std::array<Real, Dim> point{};
      for (int v = 0; v <= Dim; ++v) {
        for (int d = 0; d < Dim; ++d) {
          point[d] += static_cast<Real>(weight[v]) * vertices[v][d];
        }
      }
      for (int d = 0; d < Dim; ++d) {
        point[d] /= static_cast<Real>(denom);
      }
      samples.push_back(point);
    }
    // Odometer over the first Dim weights; the last is determined by them.
    int axis = 0;
    for (; axis < Dim; ++axis) {
      if (++weight[axis] <= denom) {
        break;
      }
      weight[axis] = 0;
    }
    if (axis == Dim) {
      break;
    }
  }
  return samples;
}

// The routing grid must be the shared one, or a cell id means something
// different on each rank and every lookup below is meaningless.
//
// Its resolution therefore has to come from the global element count. The
// local count, `mesh.nelems()`, includes ghost copies and differs per rank,
// so this only means something on a mesh that really has ghosts.
template <int Dim>
void check_shared_grid(Omega_h::Mesh& mesh,
                       const pcms::CandidateRankTable<Dim>& table)
{
  auto comm = mesh.comm();
  const auto& grid = table.GetGrid();
  const auto global_count = static_cast<LO>(mesh.nglobal_ents(mesh.dim()));
  // what Omega_h computes for the whole mesh: its box, about one element per
  // cell
  const auto bbox = Omega_h::get_bounding_box<Dim>(&mesh);
  const LO expected_divisions =
    pcms::detail::DivisionsPerAxisForMesh<Dim>(global_count);
  require(comm->allreduce(mesh.nelems(), Omega_h_Op::OMEGA_H_SUM) >
            global_count,
          "no rank holds ghost elements, so the shared-grid check is vacuous");
  require_same_on_all_ranks(comm, global_count,
                            "global element count differs between ranks");

  for (int d = 0; d < Dim; ++d) {
    require_same_on_all_ranks(comm, grid.divisions[d],
                              "grid divisions differ between ranks");
    require_same_real_on_all_ranks(comm, grid.bot_left[d], 1e-12,
                                   "grid bottom-left differs between ranks");
    require_same_real_on_all_ranks(comm, grid.edge_length[d], 1e-12,
                                   "grid extent differs between ranks");
    // ...and the grid is the one of the whole mesh.
    require(grid.divisions[d] == expected_divisions,
            "routing grid is not about one element per cell");
    require(grid.bot_left[d] == bbox.min[d],
            "routing grid does not start at the mesh's box");
    require(grid.edge_length[d] == bbox.max[d] - bbox.min[d],
            "routing grid does not span the mesh's box");
  }

  if (comm->rank() == 0) {
    std::printf("routing grid: %lld x %lld cells over [%.3f, %.3f]\n",
                static_cast<long long>(grid.divisions[0]),
                static_cast<long long>(grid.divisions[Dim - 1]),
                grid.bot_left[0], grid.bot_left[0] + grid.edge_length[0]);
  }
}

// Helper: this rank's element vertices, and which of them it owns.
struct ElementGeom
{
  std::vector<std::array<std::array<Real, 3>, 4>> vertices; // [elem][vert][dim]
  std::vector<char> owned;
};

ElementGeom GatherElementGeom(Omega_h::Mesh& mesh)
{
  const int dim = mesh.dim();
  const int nverts_per_elem = dim + 1;
  const auto n_elems = mesh.nelems();
  const auto elem_verts = Omega_h::HostRead<LO>(mesh.ask_elem_verts());
  const auto coords = Omega_h::HostRead<Real>(mesh.coords());
  const auto owned = Omega_h::HostRead<Omega_h::I8>(mesh.owned(dim));

  ElementGeom geom;
  geom.vertices.resize(static_cast<size_t>(n_elems));
  geom.owned.resize(static_cast<size_t>(n_elems));
  for (LO e = 0; e < n_elems; ++e) {
    geom.owned[static_cast<size_t>(e)] = owned[e] != 0;
    for (int v = 0; v < nverts_per_elem; ++v) {
      const LO vert = elem_verts[e * nverts_per_elem + v];
      for (int d = 0; d < 3; ++d) {
        geom.vertices[static_cast<size_t>(e)][static_cast<size_t>(v)]
                     [static_cast<size_t>(d)] =
          d < dim ? coords[vert * dim + d] : 0.0;
      }
    }
  }
  return geom;
}

// The guarantee: a point inside an element this rank owns must route back to
// this rank. Sampled over a barycentric lattice so vertices, edge and face
// interiors, and the element interior are all covered.
template <int Dim>
void check_owned_points_route_to_owner(
  Omega_h::Mesh& mesh, const pcms::CandidateRankTable<Dim>& table, int denom)
{
  auto comm = mesh.comm();
  const int rank = comm->rank();
  const auto geom = GatherElementGeom(mesh);

  LO n_owned = 0;
  LO n_probes = 0;
  LO n_uncovered = 0;
  std::array<Real, 3> first_uncovered{};
  for (size_t e = 0; e < geom.vertices.size(); ++e) {
    if (!geom.owned[e]) {
      continue;
    }
    ++n_owned;
    std::array<std::array<Real, Dim>, Dim + 1> vertices{};
    for (int v = 0; v <= Dim; ++v) {
      for (int d = 0; d < Dim; ++d) {
        vertices[static_cast<size_t>(v)][static_cast<size_t>(d)] =
          geom.vertices[e][static_cast<size_t>(v)][static_cast<size_t>(d)];
      }
    }
    for (const auto& sample : SimplexSamples<Dim>(vertices, denom)) {
      ++n_probes;
      Omega_h::Vector<Dim> point;
      for (int d = 0; d < Dim; ++d) {
        point[d] = sample[static_cast<size_t>(d)];
      }
      const auto candidates = table.CandidatesForPoint(point);
      if (std::find(candidates.begin(), candidates.end(), rank) ==
          candidates.end()) {
        if (n_uncovered == 0) {
          for (int d = 0; d < 3; ++d) {
            first_uncovered[static_cast<size_t>(d)] =
              sample[static_cast<size_t>(d < Dim ? d : 0)];
          }
        }
        ++n_uncovered;
      }
    }
  }

  const LO total_probes = comm->allreduce(n_probes, Omega_h_Op::OMEGA_H_SUM);
  const LO total_uncovered =
    comm->allreduce(n_uncovered, Omega_h_Op::OMEGA_H_SUM);
  const LO total_owned = comm->allreduce(n_owned, Omega_h_Op::OMEGA_H_SUM);

  if (n_uncovered > 0) {
    std::fprintf(stderr, "[rank %d] first uncovered probe (%.17g, %.17g)\n",
                 rank, first_uncovered[0], first_uncovered[1]);
  }
  if (rank == 0) {
    std::printf(
      "%dD: %lld owned elements, %lld probes, %lld not routed to their owner\n",
      Dim, static_cast<long long>(total_owned),
      static_cast<long long>(total_probes),
      static_cast<long long>(total_uncovered));
  }
  require(total_probes > 0, "no probes were generated");
  require(total_uncovered == 0,
          "a point inside an owned element did not route to its owner");
}

// The routing decision must be a function of the point alone: every rank holds
// the same table, so every rank must produce the same candidate list for the
// same point. A gather that mismatched ranks would show up here.
template <int Dim>
void check_candidate_lists_agree_across_ranks(
  Omega_h::Mesh& mesh, const pcms::CandidateRankTable<Dim>& table)
{
  auto comm = mesh.comm();
  const int nranks = table.NumRanks();
  const auto& grid = table.GetGrid();

  // Cell centers are a deterministic, rank-independent point set because the
  // grid is shared.
  const LO num_cells = grid.GetNumCells();
  const LO stride = std::max<LO>(1, num_cells / 64);
  std::vector<LO> cells;
  for (LO cell = 0; cell < num_cells; cell += stride) {
    cells.push_back(cell);
  }

  const size_t width = cells.size() * static_cast<size_t>(nranks);
  std::vector<int> local(width, -1);
  for (size_t i = 0; i < cells.size(); ++i) {
    const auto bbox = grid.GetCellBBOX(cells[i]);
    Omega_h::Vector<Dim> point;
    for (int d = 0; d < Dim; ++d) {
      point[d] = bbox.center[static_cast<size_t>(d)];
    }
    const auto candidates = table.CandidatesForPoint(point);
    for (size_t j = 0; j < candidates.size(); ++j) {
      local[i * static_cast<size_t>(nranks) + j] = candidates[j];
    }
  }

  std::vector<int> all(width * static_cast<size_t>(nranks), 0);
  MPI_Allgather(local.data(), static_cast<int>(width), MPI_INT, all.data(),
                static_cast<int>(width), MPI_INT, comm->get_impl());
  for (int r = 1; r < nranks; ++r) {
    for (size_t k = 0; k < width; ++k) {
      if (all[k] != all[static_cast<size_t>(r) * width + k]) {
        std::fprintf(stderr,
                     "[rank %d] rank %d computed a different candidate list "
                     "for sampled cell %zu\n",
                     comm->rank(), r, k / static_cast<size_t>(nranks));
        MPI_Abort(MPI_COMM_WORLD, 1);
      }
    }
  }

  if (comm->rank() == 0) {
    std::printf("%dD: %zu sampled cells give identical candidate lists on all "
                "%d ranks\n",
                Dim, cells.size(), nranks);
  }
}

// The published box must be exactly the local bounding box grown by one grid
// cell, and the box a rank
// sees for rank `r` must equal what rank `r` computed for itself, which is
// exactly what a neighbour-scoped gather silently gets wrong by returning a
// short buffer.
template <int Dim>
void check_published_bounds(Omega_h::Mesh& mesh,
                            const pcms::CandidateRankTable<Dim>& table)
{
  auto comm = mesh.comm();
  const auto& grid = table.GetGrid();

  // center, then half width; a negative half width for no box
  Kokkos::Array<Real, 2 * static_cast<size_t>(Dim)> expected{};
  for (int d = 0; d < Dim; ++d) {
    expected[static_cast<size_t>(Dim) + d] = -1;
  }
  if (mesh.nverts() > 0) {
    const auto bbox = Omega_h::find_bounding_box<Dim>(mesh.coords());
    for (int d = 0; d < Dim; ++d) {
      expected[static_cast<size_t>(d)] = (bbox.min[d] + bbox.max[d]) / 2.0;
      expected[static_cast<size_t>(Dim) + d] =
        (bbox.max[d] - bbox.min[d]) / 2.0 +
        grid.edge_length[d] / grid.divisions[d];
    }
  }
  const auto all =
    pcms::AllGatherAllRanks(comm->get_impl(), expected.data(), 2 * Dim);
  for (int r = 0; r < table.NumRanks(); ++r) {
    const auto* values = &all[static_cast<size_t>(r) * 2 * Dim];
    const auto& box = table.BoundsForRank(r);
    require(box.has_value() == (values[Dim] >= 0),
            "rank r's gathered box presence does not match rank r's own");
    if (!box) {
      continue;
    }
    for (int d = 0; d < Dim; ++d) {
      require(box->center[d] == values[d] &&
                box->half_width[d] == values[Dim + d],
              "rank r's gathered box does not match rank r's own bbox");
    }
  }

  if (comm->rank() == 0) {
    std::printf("%dD: published boxes verified against each rank's own bbox "
                "and against a rank-indexed gather\n",
                Dim);
  }
}

// A point the search may still accept just outside this rank's geometry must
// route back here.
template <int Dim>
void check_boundary_pad(const OmegaHGeometry& geometry,
                        const pcms::CandidateRankTable<Dim>& shared_table)
{
  auto& mesh = geometry.GetMesh();
  auto comm = mesh.comm();
  const int rank = comm->rank();

  const auto& shared = shared_table.GetGrid();
  const auto fine_grid = pcms::omega_h::CreateUniformGridFromMesh<Dim>(
    mesh, 8 * shared.divisions[0]);
  const pcms::CandidateRankTable<Dim> table(
    comm->get_impl(), fine_grid,
    pcms::detail::BoxOf<Dim>(pcms::omega_h::detail::PartitionOf(geometry)));

  LO n_probes = 0;
  LO n_missed = 0;
  if (mesh.nverts() > 0) {
    const auto bbox = Omega_h::find_bounding_box<Dim>(mesh.coords());
    for (int d = 0; d < Dim; ++d) {
      // Just under a cell: the farthest a point can sit outside the box and
      // still be guaranteed to lie in a cell overlapping the grown box.
      const Real reach =
        0.99 * fine_grid.edge_length[d] / fine_grid.divisions[d];
      for (int side = 0; side < 2; ++side) {
        Omega_h::Vector<Dim> probe;
        for (int e = 0; e < Dim; ++e) {
          probe[e] = (bbox.min[e] + bbox.max[e]) / 2.0;
        }
        probe[d] = side == 0 ? bbox.min[d] - reach : bbox.max[d] + reach;
        ++n_probes;
        const auto candidates = table.CandidatesForPoint(probe);
        if (std::find(candidates.begin(), candidates.end(), rank) ==
            candidates.end()) {
          ++n_missed;
        }
      }
    }
  }

  const LO total_probes = comm->allreduce(n_probes, Omega_h_Op::OMEGA_H_SUM);
  const LO total_missed = comm->allreduce(n_missed, Omega_h_Op::OMEGA_H_SUM);
  if (rank == 0) {
    std::printf("%dD boundary pad: %lld probes just under a cell outside a "
                "rank's bounding box, %lld not routed back\n",
                Dim, static_cast<long long>(total_probes),
                static_cast<long long>(total_missed));
  }
  require(total_missed == 0, "a point less than a cell outside a rank's "
                             "geometry was not routed to that rank");
}

// A rank with no local geometry can find nothing, so it must publish no box
// and never be a routing candidate.
template <int Dim>
void check_empty_ranks(Omega_h::Mesh& mesh,
                       const pcms::CandidateRankTable<Dim>& table)
{
  auto comm = mesh.comm();
  const int nranks = table.NumRanks();
  const auto nverts_all =
    pcms::AllGatherAllRanks(comm->get_impl(), static_cast<LO>(mesh.nverts()));
  const auto& grid = table.GetGrid();

  LO n_empty = 0;
  for (int r = 0; r < nranks; ++r) {
    if (nverts_all[r] != 0) {
      continue;
    }
    ++n_empty;
    require(!table.BoundsForRank(r).has_value(),
            "a rank with no geometry published a box");
    for (LO cell = 0; cell < grid.GetNumCells(); ++cell) {
      const auto center = grid.GetCellBBOX(cell).center;
      const auto candidates = table.CandidatesForPoint(center);
      require(std::find(candidates.begin(), candidates.end(), r) ==
                candidates.end(),
              "an empty rank is a routing candidate");
    }
  }

  // `n_empty` is already global: every rank holds the same gathered view, so it
  // must not be reduced again.
  if (comm->rank() == 0) {
    std::printf("%dD: %lld rank(s) with no local geometry\n", Dim,
                static_cast<long long>(n_empty));
  }
}

// ---- 2. local pass, 3. full search ----

// A centroid lies strictly inside its own element, so the geometrically right
// answer is that element. That makes ownership of the answer unambiguous: an
// owned element must be answerable here, a ghost must not be.
template <int Dim>
void check_local_ownership(const OmegaHGeometry& geometry)
{
  auto& mesh = geometry.GetMesh();
  const auto n_elems = mesh.nelems();
  const auto owned = Omega_h::HostRead<Omega_h::I8>(mesh.owned(Dim));
  require(mesh.nghost_layers() > 0, "mesh is not ghosted");

  const auto centroids =
    Omega_h::HostRead<Real>(pcms::utility::get_entity_centroids(mesh, Dim));
  Kokkos::View<Real**> points("centroids", n_elems, Dim);
  auto points_h = Kokkos::create_mirror_view(points);
  for (LO i = 0; i < n_elems; ++i) {
    for (int d = 0; d < Dim; ++d) {
      points_h(i, d) = centroids[i * Dim + d];
    }
  }
  Kokkos::deep_copy(points, points_h);

  const auto located =
    pcms::omega_h::detail::LocateOwnedElements(geometry, points);
  require(located.size() == static_cast<size_t>(n_elems),
          "one answer per point expected");

  LO n_here = 0;
  LO n_ghost = 0;
  LO n_wrong = 0;
  LO n_owned = 0;
  for (LO i = 0; i < n_elems; ++i) {
    const LO e = located[static_cast<size_t>(i)];
    if (owned[i] != 0) {
      ++n_owned;
      // an owned element answers for its own centroid
      n_here += e == i ? 1 : 0;
      n_wrong += e == i ? 0 : 1;
    } else {
      ++n_ghost;
      // a ghost's centroid is not this rank's to answer
      n_wrong += e < 0 ? 0 : 1;
    }
  }

  auto comm = mesh.comm();
  const LO total_here = comm->allreduce(n_here, Omega_h_Op::OMEGA_H_SUM);
  const LO total_ghost = comm->allreduce(n_ghost, Omega_h_Op::OMEGA_H_SUM);
  const LO total_wrong = comm->allreduce(n_wrong, Omega_h_Op::OMEGA_H_SUM);
  const LO total_owned = comm->allreduce(n_owned, Omega_h_Op::OMEGA_H_SUM);
  if (comm->rank() == 0) {
    std::printf(
      "local pass over %lld owned and %lld ghost element centroids: "
      "%lld answered here, %lld errors\n",
      static_cast<long long>(total_owned), static_cast<long long>(total_ghost),
      static_cast<long long>(total_here), static_cast<long long>(total_wrong));
  }
  require(total_wrong == 0, "a centroid was answered by the wrong element, or "
                            "a ghost's centroid was answered here");
  require(total_here == total_owned,
          "not every owned element was answerable on its owner");
  require(total_ghost > 0, "no ghost element, so the ownership distinction is "
                           "not being exercised");
}

// Every rank locates every owned element centroid in the decomposition.
//
// Each point is therefore answered by the rank that owns it, locally, and by
// every other rank, through routing. Both paths must agree on the owning rank
// and on the element -- that is the cross-path consistency the merge rule
// exists to guarantee.
template <int Dim>
void check_distributed_locate(
  const std::shared_ptr<const OmegaHGeometry>& geometry)
{
  auto& mesh = geometry->GetMesh();
  const int rank = mesh.comm()->rank();

  // Every owned element centroid in the decomposition, plus one point far
  // outside the domain on every axis.
  auto gathered = distributed_test::GatherOwnedCentroids(mesh);
  const int total = gathered.total;
  const auto& expected_owner = gathered.contributor;
  const auto& expected_element = gathered.local_id;
  const LO n_local = static_cast<LO>(
    std::count(expected_owner.begin(), expected_owner.end(), rank));
  for (int d = 0; d < Dim; ++d) {
    gathered.coords.push_back(2.0);
  }
  const LO n_points = static_cast<LO>(total) + 1;
  const auto points = ToPoints(gathered.coords, Dim);

  const auto routing = MakeRouting<Dim>(*geometry);
  const auto results = LocateWith(routing, *geometry, points);
  require(results.size() == static_cast<size_t>(n_points),
          "one result per point expected");

  LO n_wrong_owner = 0;
  LO n_wrong_element = 0;
  LO n_not_found = 0;
  for (int i = 0; i < total; ++i) {
    const auto& r = results[static_cast<size_t>(i)];
    if (r.rank < 0) {
      ++n_not_found;
      continue;
    }
    if (r.rank != expected_owner[static_cast<size_t>(i)]) {
      ++n_wrong_owner;
    }
    if (r.entity != expected_element[static_cast<size_t>(i)]) {
      ++n_wrong_element;
    }
  }
  // A point no rank placed must not name an element, so a caller cannot
  // mistake it for a location.
  const auto& outside = results[static_cast<size_t>(total)];
  const bool outside_not_found = outside.rank == -1 && outside.entity == -1;

  auto comm = mesh.comm();
  const LO t_not_found = comm->allreduce(n_not_found, Omega_h_Op::OMEGA_H_SUM);
  const LO t_wrong_owner =
    comm->allreduce(n_wrong_owner, Omega_h_Op::OMEGA_H_SUM);
  const LO t_wrong_element =
    comm->allreduce(n_wrong_element, Omega_h_Op::OMEGA_H_SUM);
  const LO t_points = comm->allreduce(n_points, Omega_h_Op::OMEGA_H_SUM);
  const LO t_routed_away =
    comm->allreduce(static_cast<LO>(total) - n_local, Omega_h_Op::OMEGA_H_SUM);

  if (rank == 0) {
    std::printf(
      "located %lld gathered points (%lld queries per rank left their rank): "
      "%lld not found, %lld wrong owner, %lld wrong element\n",
      static_cast<long long>(t_points), static_cast<long long>(t_routed_away),
      static_cast<long long>(t_not_found),
      static_cast<long long>(t_wrong_owner),
      static_cast<long long>(t_wrong_element));
  }

  require(outside_not_found,
          "a point outside the domain was reported as located");
  require(t_not_found == 0, "a point inside the domain was not located");
  require(t_wrong_owner == 0,
          "a point was attributed to the wrong owning rank");
  require(t_wrong_element == 0, "a point resolved to the wrong element");
  require(t_routed_away > 0,
          "no query left its rank, so routing was not exercised");

  // The distributed geometry routes the same way.
  const auto distributed = pcms::omega_h::CreateDistributedGeometry(geometry);
  const auto through_geometry = distributed->LocateOwners(points, {});
  LO n_geometry_differs = 0;
  for (size_t i = 0; i < results.size(); ++i) {
    if (through_geometry[i].rank != results[i].rank ||
        through_geometry[i].entity != results[i].entity) {
      ++n_geometry_differs;
    }
  }
  require(comm->allreduce(n_geometry_differs, Omega_h_Op::OMEGA_H_SUM) == 0,
          "the distributed geometry located a point differently");

  // Determinism: the same batch twice must give the same answer and the same
  // routing work.
  const auto pass_one = LocateWith(routing, *geometry, points);
  const auto routed_one = routing.LastRoutedPointCount();
  const auto pass_two = LocateWith(routing, *geometry, points);
  const auto routed_two = routing.LastRoutedPointCount();

  LO n_unresolved_results = 0;
  for (const auto& r : pass_one) {
    if (r.rank < 0) {
      ++n_unresolved_results;
    }
  }

  LO n_unstable = 0;
  for (size_t i = 0; i < results.size(); ++i) {
    if (pass_two[i].rank != results[i].rank ||
        pass_two[i].entity != results[i].entity) {
      ++n_unstable;
    }
  }

  if (rank == 0) {
    std::printf("routed %zu points on the first pass, %zu on the second\n",
                routed_one, routed_two);
  }
  require(routed_one > 0, "the first pass routed nothing");
  require(routed_two == routed_one,
          "repeating a batch changed the routing work");
  require(n_unresolved_results > 0, "the out-of-domain probe was located");
  require(comm->allreduce(n_unstable, Omega_h_Op::OMEGA_H_SUM) == 0,
          "repeating a batch gave a different answer");

  // A batch of points outside the global bounding box needs no communication at
  // all: no element can contain them, so not a single query is routed.
  // One past each end of the first axis, then one past the far corner.
  std::vector<Real> far;
  for (int p = 0; p < 3; ++p) {
    for (int d = 0; d < Dim; ++d) {
      Real x = 0.5;
      if (p == 0 && d == 0) {
        x = 2.0;
      } else if (p == 1 && d == 0) {
        x = -1.0;
      } else if (p == 2 && d == Dim - 1) {
        x = 5.0;
      }
      far.push_back(x);
    }
  }
  const auto far_results = LocateWith(routing, *geometry, ToPoints(far, Dim));
  const std::size_t far_routed = routing.LastRoutedPointCount();
  LO n_far_located = 0;
  for (const auto& r : far_results) {
    if (r.rank >= 0) {
      ++n_far_located;
    }
  }
  require(far_routed == 0, "a point outside the mesh bounding box was routed");
  require(comm->allreduce(n_far_located, Omega_h_Op::OMEGA_H_SUM) == 0,
          "a point outside the mesh bounding box was reported as located");
}

// The global search grid's resolution can be chosen by the caller. Any
// resolution must give the same answers -- it only changes how many candidate
// ranks a point is sent to -- and a resolution that differs between ranks must
// be rejected on every rank, since cell ids would then mean different things.
template <int Dim>
void check_grid_divisions(const OmegaHGeometry& geometry)
{
  auto& mesh = geometry.GetMesh();
  const auto gathered = distributed_test::GatherOwnedCentroids(mesh);
  const auto points = ToPoints(gathered.coords, Dim);

  const auto by_default = MakeRouting<Dim>(geometry);
  const auto expected = LocateWith(by_default, geometry, points);

  LO n_differ = 0;
  for (const LO divisions : {LO{3}, LO{37}}) {
    const auto custom = MakeRouting<Dim>(geometry, divisions);
    for (int d = 0; d < Dim; ++d) {
      require(custom.GetTable().GetGrid().divisions[d] == divisions,
              "the routing did not use the requested grid resolution");
    }
    const auto got = LocateWith(custom, geometry, points);
    for (size_t i = 0; i < got.size(); ++i) {
      if (got[i].rank != expected[i].rank ||
          got[i].entity != expected[i].entity) {
        ++n_differ;
      }
    }
  }
  require(mesh.comm()->allreduce(n_differ, Omega_h_Op::OMEGA_H_SUM) == 0,
          "a custom grid resolution changed where a point was located");

  bool threw = false;
  try {
    const auto mismatched =
      MakeRouting<Dim>(geometry, 10 + mesh.comm()->rank());
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  require(threw, "a grid resolution that differs between ranks was accepted");

  if (mesh.comm()->rank() == 0) {
    std::printf("%dD: custom grid resolutions give the same answers; a "
                "mismatched one is rejected\n",
                Dim);
  }
}

template <int Dim>
void run_all(Omega_h::CommPtr world)
{
  auto mesh = distributed_test::BuildGhostedBox<Dim>(world);
  if (world->rank() == 0) {
    std::printf("--- %dD, %d ranks ---\n", Dim, world->size());
  }
  const auto geometry = std::make_shared<const OmegaHGeometry>(
    mesh, pcms::csys::CreateCartesian(Dim));

  const auto routing = MakeRouting<Dim>(*geometry);
  const auto& table = routing.GetTable();
  check_shared_grid(mesh, table);
  check_published_bounds<Dim>(mesh, table);
  check_owned_points_route_to_owner(mesh, table, /*denom=*/Dim == 2 ? 4 : 3);
  check_candidate_lists_agree_across_ranks(mesh, table);
  check_boundary_pad<Dim>(*geometry, table);
  check_empty_ranks(mesh, table);

  check_local_ownership<Dim>(*geometry);
  check_distributed_locate<Dim>(geometry);
  check_grid_divisions<Dim>(*geometry);
}

} // namespace

int main(int argc, char** argv)
{
  try {
    MPI_Init(&argc, &argv);
    {
      Omega_h::Library library(&argc, &argv);
      auto world = library.world();
      require(world->size() >= 2, "test requires at least 2 MPI ranks");

      run_all<2>(world);
      run_all<3>(world);

      if (world->rank() == 0) {
        std::printf("distributed search test passed\n");
      }
    }
    MPI_Finalize();
    return 0;
  } catch (const std::exception& e) {
    distributed_test::AbortAllRanks(e.what());
  } catch (...) {
    distributed_test::AbortAllRanks("unknown exception");
  }
}
