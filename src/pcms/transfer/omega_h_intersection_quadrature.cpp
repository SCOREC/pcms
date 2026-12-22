#include "pcms/transfer/omega_h_intersection_quadrature.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/backends/omega_h/omega_h_geometry.hpp"
#include "pcms/geometry/detail/geometry.hpp"
#include "pcms/transfer/omega_h_form_integrator_utils.hpp"
#include "pcms/field/out_of_bounds_policy.hpp"
#include "pcms/localization/distributed_localization.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/detail/print.hpp"
#include "pcms/utility/mpi_utilities.hpp"
#include <Omega_h_for.hpp>
#include <Omega_h_shape.hpp>
#include <algorithm>
#include <string>
#include <vector>

namespace pcms::omega_h
{

namespace
{

using localization::detail::Candidates;
// per element, the rank that will own it
using Owners = Kokkos::View<int*, DeviceMemorySpace>;
using ExecutionSpace = DeviceMemorySpace::execution_space;

// A copy of `mesh` with only the tags its structure and a geometry of it need,
// so that moving the copy does not move the mesh's fields
std::shared_ptr<Omega_h::Mesh> MeshOnlyCopy(Omega_h::Mesh& mesh)
{
  auto copy = std::make_shared<Omega_h::Mesh>(mesh);
  for (Omega_h::Int d = 0; d <= copy->dim(); ++d) {
    std::vector<std::string> names;
    for (Omega_h::Int i = 0; i < copy->ntags(d); ++i) {
      const auto& name = copy->get_tag(d, i)->name();
      if (name != "coordinates" && name != "global" && name != "class_id" &&
          name != "class_dim") {
        names.push_back(name);
      }
    }
    for (const auto& name : names) {
      copy->remove_tag(d, name);
    }
  }
  return copy;
}

// per element of `mesh`, the ranks whose target part it may overlap, ascending
Candidates NeedingRanks(const localization::RankMap& target,
                        Omega_h::Mesh& mesh)
{
  return target.QueryBySimplices(mesh.coords().view(),
                                 mesh.ask_elem_verts().view());
}

// per element of `mesh`, the target rank whose part holds its centroid, as the
// target's distributed search classifies it (the lowest rank that finds it);
// this rank for a centroid no rank finds. Collective.
Owners CentroidOwners(const OmegaHGeometry& target, Omega_h::Mesh& mesh)
{
  const int dim = mesh.dim();
  const int rank = mesh.comm()->rank();
  const LO n = mesh.nelems();
  const auto coords = mesh.coords();
  const auto elem_verts = mesh.ask_elem_verts();
  Kokkos::View<Real**, DeviceMemorySpace> centroids("centroids", n, dim);
  Kokkos::parallel_for(
    "pcms::omega_h::Centroids", Kokkos::RangePolicy<ExecutionSpace>(0, n),
    KOKKOS_LAMBDA(const LO e) {
      for (int d = 0; d < dim; ++d) {
        Real sum = 0;
        for (int v = 0; v <= dim; ++v) {
          sum += coords[elem_verts[e * (dim + 1) + v] * dim + d];
        }
        centroids(e, d) = sum / (dim + 1);
      }
    });
  const auto bound =
    target.Bind(CoordinateView<DeviceMemorySpace>(
                  target.GetCoordinateSystem(), MakeConstRank2View(centroids)),
                OutOfBoundsPolicy{OutOfBoundsMode::FILL});
  const auto binding =
    std::dynamic_pointer_cast<const localization::DistributedBinding>(bound);
  PCMS_ALWAYS_ASSERT(binding != nullptr);
  const auto& routing = binding->Localization().routing;

  const Owners owners("owners", n);
  Kokkos::deep_copy(owners, rank);
  // the centroids other ranks find, grouped by rank
  const auto remote = routing.remote_rows;
  LO begin = 0;
  for (size_t r = 0; r < routing.remote_counts.size(); ++r) {
    const LO end = begin + routing.remote_counts[r];
    const auto owner = static_cast<int>(r);
    Kokkos::parallel_for(
      "pcms::omega_h::RemoteCentroids",
      Kokkos::RangePolicy<ExecutionSpace>(begin, end),
      KOKKOS_LAMBDA(const LO k) { owners(remote(k)) = owner; });
    begin = end;
  }
  return owners;
}

// Gives each rank that `needing` lists for some element, but that `owners`
// leaves without elements, one of the elements listed for it, so ghost layers
// can grow from it to the rest. Each rank keeps its element of the lowest
// global id, so giving elements away leaves no rank empty. Collective.
void FillEmptyRanks(Omega_h::Mesh& mesh, const Candidates& needing,
                    const Owners& owners)
{
  const int size = mesh.comm()->size();
  const MPI_Comm comm = mesh.comm()->get_impl();
  const LO n = mesh.nelems();
  const auto offsets = needing.offsets;
  const auto ranks = needing.ranks;
  const auto globals = mesh.globals(mesh.dim());

  // the element each rank keeps, none for a rank left empty
  constexpr GO none = Kokkos::Experimental::finite_max_v<GO>;
  Kokkos::View<GO*, DeviceMemorySpace> kept("kept_gids", size);
  Kokkos::deep_copy(kept, none);
  Kokkos::parallel_for(
    "pcms::omega_h::ChooseKept", Kokkos::RangePolicy<ExecutionSpace>(0, n),
    KOKKOS_LAMBDA(const LO e) {
      Kokkos::atomic_min(&kept(owners(e)), globals[e]);
    });
  auto kept_h = Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, kept);
  MPI_Allreduce(MPI_IN_PLACE, kept_h.data(), size, MPI_INT64_T, MPI_MIN, comm);
  if (std::find(kept_h.data(), kept_h.data() + size, none) ==
      kept_h.data() + size) {
    return;
  }
  Kokkos::deep_copy(kept, kept_h);

  // per empty rank, the lowest global id of an element listed for it
  Kokkos::View<GO*, DeviceMemorySpace> chosen("seed_gids", size);
  Kokkos::deep_copy(chosen, none);
  Kokkos::parallel_for(
    "pcms::omega_h::ChooseSeeds", Kokkos::RangePolicy<ExecutionSpace>(0, n),
    KOKKOS_LAMBDA(const LO e) {
      if (globals[e] == kept(owners(e))) {
        return;
      }
      for (LO j = offsets(e); j < offsets(e + 1); ++j) {
        if (kept(ranks(j)) == none) {
          Kokkos::atomic_min(&chosen(ranks(j)), globals[e]);
        }
      }
    });
  auto chosen_h =
    Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, chosen);
  MPI_Allreduce(MPI_IN_PLACE, chosen_h.data(), size, MPI_INT64_T, MPI_MIN,
                comm);
  Kokkos::deep_copy(chosen, chosen_h);

  // an element chosen for several ranks goes to the lowest of them
  Kokkos::parallel_for(
    "pcms::omega_h::MoveSeeds", Kokkos::RangePolicy<ExecutionSpace>(0, n),
    KOKKOS_LAMBDA(const LO e) {
      int seed_for = -1;
      for (LO j = offsets(e); j < offsets(e + 1); ++j) {
        const int r = ranks(j);
        if (chosen(r) == globals[e] && (seed_for == -1 || r < seed_for)) {
          seed_for = r;
        }
      }
      if (seed_for != -1) {
        owners(e) = seed_for;
      }
    });
}

// Each owner checks its own elements against the copies Omega_h records for
// them, so nothing is exchanged beyond building that record. The map's list is
// a superset, so a looser map asks for more ghost layers than are needed.
GO CountMissing(Omega_h::Mesh& copy, const localization::RankMap& target_map)
{
  const int rank = copy.comm()->rank();
  const int dim = copy.dim();
  const auto needing = NeedingRanks(target_map, copy);
  const auto copies = copy.ask_dist(dim).invert();
  const auto elem_copies = copies.roots2items();
  const auto copy_ranks = copies.items2ranks();
  const auto owned = copy.owned(dim);
  const auto offsets = needing.offsets;
  const auto ranks = needing.ranks;
  GO missing = 0;
  Kokkos::parallel_reduce(
    "pcms::omega_h::CountMissing",
    Kokkos::RangePolicy<ExecutionSpace>(0, copy.nelems()),
    KOKKOS_LAMBDA(const LO e, GO& count) {
      if (!owned[e]) {
        return;
      }
      for (LO j = offsets(e); j < offsets(e + 1); ++j) {
        bool held = ranks(j) == rank;
        for (LO c = elem_copies[e]; !held && c < elem_copies[e + 1]; ++c) {
          held = copy_ranks[c] == ranks(j);
        }
        count += held ? 0 : 1;
      }
    },
    missing);
  MPI_Allreduce(MPI_IN_PLACE, &missing, 1, MPI_INT64_T, MPI_SUM,
                copy.comm()->get_impl());
  return missing;
}

// Where each rank takes its elements from, as Omega_h::Mesh::migrate needs, to
// give each element of `mesh` to its rank in `owners`. Collective.
// @return per element this rank will own, the rank and local index it comes
//         from, grouped by that rank
Omega_h::Remotes MigrationSources(Omega_h::Mesh& mesh, const Owners& owners)
{
  const MPI_Comm comm = mesh.comm()->get_impl();
  const auto size = static_cast<size_t>(mesh.comm()->size());
  const auto owners_h =
    Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, owners);
  const auto n = static_cast<LO>(owners_h.extent(0));
  std::vector<int> send_counts(size, 0);
  for (LO e = 0; e < n; ++e) {
    ++send_counts[static_cast<size_t>(owners_h(e))];
  }
  // the local indices of the elements, grouped by the rank they go to
  auto next = pcms::detail::DisplacementsOf(send_counts);
  std::vector<LO> send(static_cast<size_t>(n));
  for (LO e = 0; e < n; ++e) {
    send[static_cast<size_t>(next[static_cast<size_t>(owners_h(e))]++)] = e;
  }
  std::vector<int> recv_counts;
  const auto recv =
    pcms::detail::ExchangeRecords(comm, send_counts, send, recv_counts);
  Omega_h::HostWrite<Omega_h::I32> from_ranks(static_cast<LO>(recv.size()));
  Omega_h::HostWrite<Omega_h::LO> from_idxs(static_cast<LO>(recv.size()));
  LO k = 0;
  for (size_t r = 0; r < size; ++r) {
    for (int i = 0; i < recv_counts[r]; ++i, ++k) {
      from_ranks[k] = static_cast<Omega_h::I32>(r);
      from_idxs[k] = recv[static_cast<size_t>(k)];
    }
  }
  return {Omega_h::Read<Omega_h::I32>(from_ranks.write()),
          Omega_h::LOs(from_idxs.write())};
}

// A mesh-only copy of `source` whose part on each rank holds every source
// element that may overlap the rank's part of `target`. Each element has one
// owner; a rank that needs an element it does not own holds a ghost of it.
// Collective.
//
// Each element first moves to the target rank whose part holds its centroid
// (it stays if that is no rank, or this one), so that a rank owns the source
// elements centered in its part. Then Omega_h's ghost layers grow, one at a
// time, until every rank holds every source element its part overlaps.
std::shared_ptr<Omega_h::Mesh> GatherOverlappingSource(
  Omega_h::Mesh& source, const OmegaHGeometry& target)
{
  const auto* target_map = target.GetRankMap();
  PCMS_ALWAYS_ASSERT(target_map != nullptr);
  auto copy = MeshOnlyCopy(source);
  copy->set_parting(OMEGA_H_ELEM_BASED);
  const int rank = copy->comm()->rank();

  // 1. move each element to the target rank holding its centroid
  const auto owners = CentroidOwners(target, *copy);
  FillEmptyRanks(*copy, NeedingRanks(*target_map, *copy), owners);
  auto sources = MigrationSources(*copy, owners);
  copy->migrate(sources);

  // 2. add ghost layers until no rank misses an element
  int layers = 0;
  GO total = copy->nglobal_ents(copy->dim());
  for (GO missing = CountMissing(*copy, *target_map); missing > 0;
       missing = CountMissing(*copy, *target_map)) {
    ++layers;
    // (the two-argument overload's second argument is `verbose`)
    copy->set_parting(OMEGA_H_GHOSTED, layers, false);
    // a layer that adds no copy anywhere cannot be followed by one that does
    GO held = copy->nelems();
    MPI_Allreduce(MPI_IN_PLACE, &held, 1, MPI_INT64_T, MPI_SUM,
                  copy->comm()->get_impl());
    if (held == total) {
      throw pcms_error("CreateIntersectionQuadrature: ghost layers stopped "
                       "growing before every rank held the source elements "
                       "its part overlaps");
    }
    total = held;
  }
  if (rank == 0) {
    pcms::detail::printInfo(
      "pcms: distributed intersection quadrature: %d ghost layer(s)\n", layers);
  }
  return copy;
}

template <int Dim>
Quadrature CreateIntersectionQuadratureImpl(
  std::shared_ptr<const OmegaHGeometry> source,
  std::shared_ptr<const OmegaHGeometry> target, int order)
{
  // the reference rule's weights sum to 1 / Dim!
  constexpr Real ReferenceFactor = (Dim == 3) ? 6.0 : 2.0;
  Omega_h::Mesh& target_mesh = target->GetMesh();
  const auto intersections = intersectTargets(*source, target_mesh);
  const auto tgt_coords = target_mesh.coords();
  const auto tgt_elems2nodes = target_mesh.ask_down(Dim, Omega_h::VERT).ab2b;
  const auto src_coords = source->GetMesh().coords();
  const auto src_elems2nodes =
    source->GetMesh().ask_down(Dim, Omega_h::VERT).ab2b;
  const transfer::detail::IntegrationData<Dim> rule(order);
  const int npts = rule.size();
  const auto bary_coords = rule.bary_coords;
  const auto rule_weights = rule.weights;
  const int nelems = target_mesh.nelems();
  // the owned target elements only: a ghosted mesh also holds copies of its
  // neighbours'
  const auto owned = target_mesh.owned(Dim);

  Omega_h::Write<Omega_h::LO> counts(nelems, 0, "quadrature_counts");
  Kokkos::parallel_for(
    "CreateIntersectionQuadrature::count", nelems, KOKKOS_LAMBDA(int elm) {
      if (!owned[elm]) {
        return;
      }
      int count = 0;
      transfer::detail::ForEachIntersectionSubsimplex<Dim>(
        elm, intersections, tgt_coords, src_coords, tgt_elems2nodes,
        src_elems2nodes,
        [&](const Omega_h::Few<Omega_h::Vector<Dim>, Dim + 1>&, int,
            Omega_h::Real) { count += npts; });
      counts[elm] = count;
    });
  const auto offsets =
    Omega_h::offset_scan(Omega_h::Read<Omega_h::LO>(counts), "offsets");
  const int num_points = offsets.last();

  Kokkos::View<Real**, DeviceMemorySpace> coords("quadrature_coords",
                                                 num_points, Dim);
  Kokkos::View<LO*, DeviceMemorySpace> target_elements("target_elements",
                                                       num_points);
  Kokkos::View<LO*, DeviceMemorySpace> source_elements("source_elements",
                                                       num_points);
  Kokkos::View<Real*, DeviceMemorySpace> weights("quadrature_weights",
                                                 num_points);
  Kokkos::parallel_for(
    "CreateIntersectionQuadrature::fill", nelems, KOKKOS_LAMBDA(int elm) {
      if (!owned[elm]) {
        return;
      }
      int i = offsets[elm];
      transfer::detail::ForEachIntersectionSubsimplex<Dim>(
        elm, intersections, tgt_coords, src_coords, tgt_elems2nodes,
        src_elems2nodes,
        [&](const Omega_h::Few<Omega_h::Vector<Dim>, Dim + 1>& sub, int src_elm,
            Omega_h::Real measure) {
          for (int q = 0; q < npts; ++q, ++i) {
            Omega_h::Vector<Dim + 1> bary;
            for (int k = 0; k <= Dim; ++k) {
              bary[k] = bary_coords(q, k);
            }
            const auto pt =
              transfer::detail::GlobalFromBarycentric<Dim>(bary, sub);
            for (int d = 0; d < Dim; ++d) {
              coords(i, d) = pt[d];
            }
            target_elements(i) = elm;
            source_elements(i) = src_elm;
            weights(i) = rule_weights(q) * ReferenceFactor * measure;
          }
        });
    });
  auto quadrature = pcms::detail::BindQuadrature(
    *target,
    CoordinateView<DeviceMemorySpace>(target->GetCoordinateSystem(),
                                      MakeConstRank2View(coords)),
    weights, OwnerHints{target, Dim, target_elements});
  quadrature.other = OwnerHints{std::move(source), Dim, source_elements};
  quadrature.degree = order;
  return quadrature;
}

} // namespace

Quadrature CreateIntersectionQuadrature(std::shared_ptr<const Geometry> source,
                                        std::shared_ptr<const Geometry> target,
                                        int order)
{
  auto s = std::dynamic_pointer_cast<const OmegaHGeometry>(std::move(source));
  auto t = std::dynamic_pointer_cast<const OmegaHGeometry>(std::move(target));
  if (s == nullptr || t == nullptr) {
    throw pcms_error("CreateIntersectionQuadrature: the geometries must be "
                     "Omega_h geometries");
  }
  for (const auto* geometry : {s.get(), t.get()}) {
    if (!pcms::detail::SameCoordinateSystem(
          geometry->GetCoordinateSystem(),
          csys::CreateCartesian(geometry->GetMesh().dim()))) {
      throw pcms_error("CreateIntersectionQuadrature: the geometries must be "
                       "in the Cartesian system of their mesh dimension");
    }
  }
  auto& source_mesh = s->GetMesh();
  auto& target_mesh = t->GetMesh();
  if (source_mesh.dim() != target_mesh.dim()) {
    throw pcms_error("CreateIntersectionQuadrature: the meshes' dimensions "
                     "differ");
  }
  // order 1 is the lowest rule; it is exact for order 0
  order = std::max(1, order);
  const auto create = [&](std::shared_ptr<const OmegaHGeometry> source) {
    if (target_mesh.dim() == 3) {
      return CreateIntersectionQuadratureImpl<3>(std::move(source), t, order);
    }
    return CreateIntersectionQuadratureImpl<2>(std::move(source), t, order);
  };
  const bool distributed =
    source_mesh.comm()->size() > 1 || target_mesh.comm()->size() > 1;
  if (&source_mesh == &target_mesh || !distributed) {
    return create(std::move(s));
  }

  // Two different partitioned meshes: each rank intersects its part of the
  // target with a copy of the source elements that may overlap it.
  int same = MPI_UNEQUAL;
  MPI_Comm_compare(source_mesh.comm()->get_impl(),
                   target_mesh.comm()->get_impl(), &same);
  if (same != MPI_IDENT && same != MPI_CONGRUENT) {
    throw pcms_error("CreateIntersectionQuadrature: partitioned meshes must "
                     "be on the same ranks");
  }
  const auto local = GatherOverlappingSource(source_mesh, *t);
  auto quadrature = create(
    std::make_shared<const OmegaHGeometry>(*local, s->GetCoordinateSystem()));
  // the source elements it names are the copy's: bind the points on the
  // source instead
  quadrature.other = {};
  return quadrature;
}

} // namespace pcms::omega_h
