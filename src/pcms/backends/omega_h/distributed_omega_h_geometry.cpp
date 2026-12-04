#include "pcms/backends/omega_h/distributed_omega_h_geometry.hpp"
#include "pcms/backends/omega_h/omega_h.hpp"
#include "pcms/utility/assert.hpp"

#include <Omega_h_array.hpp>
#include <Omega_h_bbox.hpp>

#include <variant>

namespace pcms::omega_h
{

namespace
{

// The points copied into the fixed-dimension layout the search takes.
template <int Dim>
Kokkos::View<Real* [Dim], DeviceMemorySpace> ToSearchCoords(
  Kokkos::View<const Real**, DeviceMemorySpace> points) {
  Kokkos::View<Real* [Dim], DeviceMemorySpace> out("search coords",
                                                   points.extent(0));
  Kokkos::parallel_for(
    "pcms::ToSearchCoords",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0,
                                                            points.extent(0)),
    KOKKOS_LAMBDA(LO i) {
      for (int d = 0; d < Dim; ++d) {
        out(i, d) = points(i, d);
      }
    });
  return out;
}

// The communicator of `local`'s mesh.
MPI_Comm CommOf(const std::shared_ptr<const OmegaHGeometry>& local)
{
  if (local == nullptr) {
    throw pcms_error(
      "DistributedOmegaHGeometry: the local geometry must not be null");
  }
  return local->GetMesh().comm()->get_impl();
}

} // namespace

DistributedOmegaHGeometry::DistributedOmegaHGeometry(
  std::shared_ptr<const OmegaHGeometry> local, LO grid_divisions)
  : DistributedGeometry(local, CommOf(local), detail::PartitionOf(*local),
                        grid_divisions),
    mesh_(local->GetMesh())
{
}

std::vector<LO> DistributedOmegaHGeometry::LocateOwnedEntities(
  Kokkos::View<const Real**, DeviceMemorySpace> points,
  const OwnerHints& owners) const
{
  const auto guesses =
    owners.entities.extent(0) > 0
      ? detail::ElementGuesses(mesh_, owners, "DistributedOmegaHGeometry")
      : Kokkos::View<const LO*, DeviceMemorySpace>{};
  return detail::LocateOwnedElements(
    static_cast<const OmegaHGeometry&>(*GetLocalGeometry()), points, guesses);
}

namespace detail
{

LocalPartition PartitionOf(const OmegaHGeometry& geometry)
{
  auto& mesh = geometry.GetMesh();
  const int dim = mesh.dim();
  LocalPartition partition;
  partition.dim = dim;
  partition.tolerance = geometry.GetSearchOptions().tolerance;
  const auto owned = Omega_h::HostRead<Omega_h::I8>(mesh.owned(dim));
  for (LO e = 0; e < owned.size(); ++e) {
    partition.num_owned_entities += owned[e] != 0 ? 1 : 0;
  }
  // a rank with no vertices owns no elements: it holds nothing to find
  if (mesh.nverts() > 0) {
    partition.lower.resize(static_cast<size_t>(dim));
    partition.upper.resize(static_cast<size_t>(dim));
    const auto fill = [&](const auto& bbox) {
      for (int d = 0; d < dim; ++d) {
        partition.lower[static_cast<size_t>(d)] = bbox.min[d];
        partition.upper[static_cast<size_t>(d)] = bbox.max[d];
      }
    };
    if (dim == 2) {
      fill(Omega_h::find_bounding_box<2>(mesh.coords()));
    } else {
      fill(Omega_h::find_bounding_box<3>(mesh.coords()));
    }
  }
  return partition;
}

std::vector<LO> LocateOwnedElements(
  const OmegaHGeometry& geometry,
  Kokkos::View<const Real**, DeviceMemorySpace> points,
  Kokkos::View<const LO*, DeviceMemorySpace> guesses)
{
  const auto n = static_cast<LO>(points.extent(0));
  std::vector<LO> owned_elements(static_cast<size_t>(n), -1);
  if (n == 0) {
    return owned_elements;
  }
  auto& mesh = geometry.GetMesh();
  const auto owned = Omega_h::HostRead<Omega_h::I8>(mesh.owned(mesh.dim()));
  std::visit(
    [&](const auto& search) {
      using Search = std::decay_t<decltype(search)>;
      constexpr int Dim = Search::Dimension;
      Kokkos::View<typename Search::Result*> results(
        Kokkos::view_alloc(Kokkos::WithoutInitializing,
                           "distributed search result"),
        n);
      search.Locate(ToSearchCoords<Dim>(points), guesses, results);
      // the element each result lies in, by the evaluators' rule
      const auto elements = LiftElements<Dim>(mesh, results);
      const auto results_h =
        Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, results);
      const auto elements_h =
        Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, elements);
      for (LO i = 0; i < n; ++i) {
        const LO e = elements_h(i);
        if (!results_h(i).IsOutside() && e >= 0 && owned[e] != 0) {
          owned_elements[static_cast<size_t>(i)] = e;
        }
      }
    },
    geometry.Search());
  return owned_elements;
}

} // namespace detail

std::shared_ptr<const DistributedGeometry> CreateDistributedGeometry(
  std::shared_ptr<const Geometry> local, LO grid_divisions)
{
  auto omega_h_local =
    std::dynamic_pointer_cast<const OmegaHGeometry>(std::move(local));
  if (omega_h_local == nullptr) {
    throw pcms_error("CreateDistributedGeometry: the local geometry is not "
                     "an Omega_h geometry");
  }
  return std::make_shared<DistributedOmegaHGeometry>(std::move(omega_h_local),
                                                     grid_divisions);
}

std::shared_ptr<const DistributedGeometry> CreateDistributedGeometry(
  Omega_h::Mesh& mesh, std::shared_ptr<const CoordinateSystem> system,
  OmegaHGeometryOptions options, LO grid_divisions)
{
  return CreateDistributedGeometry(
    CreateGeometry(mesh, std::move(system), std::move(options)),
    grid_divisions);
}

} // namespace pcms::omega_h
