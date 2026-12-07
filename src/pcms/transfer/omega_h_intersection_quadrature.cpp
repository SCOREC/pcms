#include "pcms/transfer/omega_h_intersection_quadrature.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/backends/omega_h/omega_h_geometry.hpp"
#include "pcms/geometry/detail/geometry.hpp"
#include "pcms/transfer/omega_h_form_integrator_utils.hpp"
#include "pcms/utility/arrays.hpp"
#include <Omega_h_for.hpp>
#include <Omega_h_shape.hpp>
#include <algorithm>

namespace pcms::omega_h
{

namespace
{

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
  // each rank intersects only its own parts of the two meshes
  if (&source_mesh != &target_mesh &&
      (source_mesh.comm()->size() > 1 || target_mesh.comm()->size() > 1)) {
    throw pcms_error(
      "CreateIntersectionQuadrature: meshes partitioned over several ranks "
      "are only supported when source and target are the same mesh");
  }
  // order 1 is the lowest rule; it is exact for order 0
  order = std::max(1, order);
  if (t->GetMesh().dim() == 3) {
    return CreateIntersectionQuadratureImpl<3>(std::move(s), std::move(t),
                                               order);
  }
  return CreateIntersectionQuadratureImpl<2>(std::move(s), std::move(t), order);
}

} // namespace pcms::omega_h
