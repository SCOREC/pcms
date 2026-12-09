#include "pcms/transfer/omega_h_intersection_quadrature.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/backends/omega_h/omega_h_geometry.hpp"
#include "pcms/backends/omega_h/point_search.hpp"
#include "pcms/geometry/detail/geometry.hpp"
#include "pcms/localization/distributed_localization.hpp"
#include "pcms/localization/overlap.hpp"
#include "pcms/localization/shapes.hpp"
#include "pcms/transfer/omega_h_form_integrator_utils.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/mpi_utilities.hpp"
#include <Omega_h_for.hpp>
#include <Omega_h_int_scan.hpp>
#include <Omega_h_remotes.hpp>
#include <Omega_h_shape.hpp>
#include <algorithm>
#include <vector>

namespace pcms::omega_h
{

namespace
{

// whether `box` is the box of a part with elements: BoxLocalization gives an
// empty part a negative half width
template <int Dim>
KOKKOS_INLINE_FUNCTION bool NonEmpty(const AABBox<Dim>& box)
{
  return box.half_width[0] >= 0;
}

// Calls op(r) for each rank r whose box element `e` of a simplex mesh
// overlaps.
template <int Dim, typename Op>
KOKKOS_INLINE_FUNCTION void ForEachOverlappingRank(
  const Omega_h::Reals& coords, const Omega_h::LOs& elem_verts, LO e,
  const Kokkos::View<const AABBox<Dim>*, DeviceMemorySpace>& boxes, Op&& op)
{
  const auto simplex =
    detail::ToSimplex<Dim>(Omega_h::gather_vectors<Dim + 1, Dim>(
      coords, Omega_h::gather_verts<Dim + 1>(elem_verts, e)));
  for (int r = 0; r < static_cast<int>(boxes.extent(0)); ++r) {
    if (NonEmpty(boxes(r)) && pcms::Overlaps(simplex, boxes(r))) {
      op(r);
    }
  }
}

// A source element a rank needs: its owner and its index there.
struct ElementRequest
{
  int rank;
  LO index;
};

// A copy of the source mesh that holds on each rank the source elements
// that overlap (pcms::Overlaps) the box of the rank's part of the target, the
// one its geometry gathered for the point search.
template <int Dim>
Omega_h::Mesh GatherOverlappingSource(Omega_h::Mesh& source_mesh,
                                      const OmegaHGeometry& target)
{
  // the box of each rank's part of the target, by rank of the communicator
  // the meshes share
  const auto* target_ranks =
    dynamic_cast<const localization::BoxLocalization<Dim>*>(
      target.GetDistributedLocalization());
  if (target_ranks == nullptr) {
    throw pcms_error("CreateIntersectionQuadrature: the target geometry has "
                     "no boxes of its ranks");
  }
  const auto boxes = target_ranks->Boxes();
  Omega_h::Mesh patch = source_mesh;
  patch.set_parting(OMEGA_H_ELEM_BASED);
  const auto comm = patch.comm();
  const MPI_Comm mpi = comm->get_impl();
  const int nranks = comm->size();
  const int rank = comm->rank();

  // for each source element, the ranks whose box it overlaps
  const auto coords = patch.coords();
  const auto elem_verts = patch.ask_elem_verts();
  const LO nelems = patch.nelems();
  Omega_h::Write<Omega_h::LO> counts(nelems, 0, "source_element_ranks");
  Kokkos::parallel_for(
    "pcms::omega_h::GatherOverlappingSource::count", nelems,
    KOKKOS_LAMBDA(LO e) {
      int count = 0;
      ForEachOverlappingRank<Dim>(coords, elem_verts, e, boxes,
                                  [&](int) { ++count; });
      counts[e] = count;
    });
  const auto offsets =
    Omega_h::offset_scan(Omega_h::Read<Omega_h::LO>(counts), "offsets");
  const LO total = offsets.last();
  Omega_h::Write<Omega_h::I32> destinations(total, "destinations");
  Omega_h::Write<Omega_h::LO> elements(total, "elements");
  Kokkos::parallel_for(
    "pcms::omega_h::GatherOverlappingSource::fill", nelems,
    KOKKOS_LAMBDA(LO e) {
      LO i = offsets[e];
      ForEachOverlappingRank<Dim>(coords, elem_verts, e, boxes, [&](int r) {
        destinations[i] = r;
        elements[i] = e;
        ++i;
      });
    });

  // each rank sends the requests for its elements to the ranks that need
  // them, grouped by destination
  const Omega_h::Read<Omega_h::I32> read_destinations(destinations);
  const Omega_h::Read<Omega_h::LO> read_elements(elements);
  const Omega_h::HostRead<Omega_h::I32> host_destinations(read_destinations);
  const Omega_h::HostRead<Omega_h::LO> host_elements(read_elements);
  std::vector<int> send_counts(static_cast<size_t>(nranks), 0);
  for (LO i = 0; i < total; ++i) {
    ++send_counts[static_cast<size_t>(host_destinations[i])];
  }
  auto next = pcms::detail::DisplacementsOf(send_counts);
  std::vector<ElementRequest> send(static_cast<size_t>(total));
  for (LO i = 0; i < total; ++i) {
    auto& slot = next[static_cast<size_t>(host_destinations[i])];
    send[static_cast<size_t>(slot++)] = {rank, host_elements[i]};
  }
  std::vector<int> recv_counts;
  const auto wanted =
    pcms::detail::ExchangeRecords(mpi, send_counts, send, recv_counts);

  // the elements this rank's copy will hold, by owner rank and index
  const auto nwanted = static_cast<LO>(wanted.size());
  Omega_h::HostWrite<Omega_h::I32> owner_ranks(nwanted);
  Omega_h::HostWrite<Omega_h::LO> owner_indices(nwanted);
  for (LO i = 0; i < nwanted; ++i) {
    owner_ranks[i] = wanted[static_cast<size_t>(i)].rank;
    owner_indices[i] = wanted[static_cast<size_t>(i)].index;
  }
  Omega_h::Remotes owners(Omega_h::Read<Omega_h::I32>(owner_ranks.write()),
                          Omega_h::LOs(owner_indices.write()));
  patch.migrate(owners);
  return patch;
}

template <int Dim>
Quadrature CreateIntersectionQuadratureImpl(
  std::shared_ptr<const OmegaHGeometry> source,
  std::shared_ptr<const OmegaHGeometry> target, int order)
{
  // the reference rule's weights sum to 1 / Dim!
  constexpr Real ReferenceFactor = (Dim == 3) ? 6.0 : 2.0;
  Omega_h::Mesh& target_mesh = target->GetMesh();
  // a gathered source can be empty on a rank: nothing to search
  const auto intersections =
    source->GetMesh().nelems() > 0
      ? intersectTargets(*source, target_mesh)
      : IntersectionResults{.tgt2src_offsets =
                              Omega_h::LOs(target_mesh.nelems() + 1, 0),
                            .tgt2src_indices = Omega_h::LOs()};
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

// The quadrature of the intersection of a partitioned source mesh with a
// different target mesh on the same ranks: each rank intersects its owned
// target elements with a copy of the source elements they overlap, gathered
// from their owners. Collective.
template <int Dim>
Quadrature CreateGatheredIntersectionQuadrature(
  std::shared_ptr<const OmegaHGeometry> source,
  std::shared_ptr<const OmegaHGeometry> target, int order)
{
  Omega_h::Mesh patch_mesh =
    GatherOverlappingSource<Dim>(source->GetMesh(), *target);
  OmegaHGeometryOptions options;
  options.search.tolerance = source->GetSearchOptions().tolerance;
  options.global_id_name = source->GetGlobalIdName();
  const auto patch = std::make_shared<const OmegaHGeometry>(
    patch_mesh, source->GetCoordinateSystem(), std::move(options));
  auto quadrature = CreateIntersectionQuadratureImpl<Dim>(patch, target, order);
  quadrature.other = {};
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
  auto& source_mesh = s->GetMesh();
  auto& target_mesh = t->GetMesh();
  if (source_mesh.dim() != target_mesh.dim()) {
    throw pcms_error("CreateIntersectionQuadrature: the source and the target "
                     "meshes differ in dimension");
  }
  // order 1 is the lowest rule; it is exact for order 0
  order = std::max(1, order);
  if (&source_mesh != &target_mesh && source_mesh.comm()->size() > 1) {
    int comparison = MPI_UNEQUAL;
    MPI_Comm_compare(source_mesh.comm()->get_impl(),
                     target_mesh.comm()->get_impl(), &comparison);
    if (comparison != MPI_IDENT && comparison != MPI_CONGRUENT) {
      throw pcms_error("CreateIntersectionQuadrature: a partitioned source "
                       "mesh needs a target mesh on the same ranks");
    }
    for (int d = 0; d <= source_mesh.dim(); ++d) {
      if (!source_mesh.has_tag(d, "global")) {
        throw pcms_error("CreateIntersectionQuadrature: a partitioned source "
                         "mesh needs the \"global\" ids of its entities of "
                         "every dimension");
      }
    }
    if (target_mesh.dim() == 3) {
      return CreateGatheredIntersectionQuadrature<3>(std::move(s), std::move(t),
                                                     order);
    }
    return CreateGatheredIntersectionQuadrature<2>(std::move(s), std::move(t),
                                                   order);
  }
  if (target_mesh.dim() == 3) {
    return CreateIntersectionQuadratureImpl<3>(std::move(s), std::move(t),
                                               order);
  }
  return CreateIntersectionQuadratureImpl<2>(std::move(s), std::move(t), order);
}

} // namespace pcms::omega_h
