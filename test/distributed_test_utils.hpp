#ifndef PCMS_TEST_DISTRIBUTED_TEST_UTILS_HPP
#define PCMS_TEST_DISTRIBUTED_TEST_UTILS_HPP

// Shared helpers for the MPI tests of distributed fields and evaluation.
//
// These tests run under mpirun without Catch2, so a failed check aborts every
// rank: a rank that just returned would leave the others blocked in the next
// collective.

#include <mpi.h>

#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_mesh.hpp>
#include <Omega_h_remotes.hpp>

#include "pcms/configuration.hpp"
#include "pcms/backends/omega_h/field_data.hpp"
#include "pcms/field/detail/simple_field_data.hpp"
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
#include "pcms/backends/omega_h_meshfields/field_data.hpp"
#endif
#include "pcms/field/analytic_function.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/utility/mesh_geometry.hpp"
#include "pcms/utility/mpi_utilities.hpp"

#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace distributed_test
{

using pcms::LO;
using pcms::Real;

/// Abort every rank with `message` unless `condition` holds.
inline void require(bool condition, const char* message)
{
  if (!condition) {
    int rank = -1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::fprintf(stderr, "[rank %d] check failed: %s\n", rank, message);
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
}

/// Report `what` and abort every rank. For exceptions escaping `main`: a rank
/// that just returned would leave the others blocked in their next collective.
[[noreturn]] inline void AbortAllRanks(const char* what) noexcept
{
  int rank = -1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  std::fprintf(stderr, "[rank %d] uncaught exception: %s\n", rank, what);
  MPI_Abort(MPI_COMM_WORLD, 1);
  std::abort(); // MPI_Abort does not return, but is not declared noreturn
}

// The unit square (2D) or cube (3D) as a simplex mesh, partitioned over
// `world` with one ghost layer. The resolution grows with the rank count so
// every rank holds some elements. `world` must have a power-of-two size:
// `Omega_h::build_box` partitions by recursive bisection.
template <int Dim>
Omega_h::Mesh BuildGhostedBox(Omega_h::CommPtr world)
{
  const int size = world->size();
  require(size > 0 && (size & (size - 1)) == 0,
          "BuildGhostedBox needs a power-of-two rank count");
  const LO n = (Dim == 2 ? 4 : 2) * world->size();
  const Real z = Dim == 2 ? 0.0 : 1.0;
  const LO nz = Dim == 2 ? 0 : n;
  auto mesh =
    Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, z, n, n, nz, false);
  mesh.set_parting(OMEGA_H_GHOSTED, 1, false);
  return mesh;
}

// The unit square as an n x n simplex mesh, split into blocks of consecutive
// elements over the first `num_parts` ranks of `library`'s world; the other
// ranks hold nothing.
inline Omega_h::Mesh BuildSquareOnSomeRanks(Omega_h::Library& library, LO n,
                                            int num_parts)
{
  const auto world = library.world();
  Omega_h::Mesh mesh(&library);
  if (world->rank() == 0) {
    mesh = Omega_h::build_box(library.self(), OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0, n,
                              n, 0);
  }
  mesh.set_comm(world);
  LO total = mesh.nelems();
  world->bcast(total);
  const int rank = world->rank();
  const LO begin = rank < num_parts ? rank * total / num_parts : 0;
  const LO end = rank < num_parts ? (rank + 1) * total / num_parts : 0;
  // the elements this rank will own, by their current rank (0) and index
  Omega_h::Remotes owners(Omega_h::Write<Omega_h::I32>(end - begin, 0),
                          Omega_h::Write<Omega_h::LO>(end - begin, begin, 1));
  mesh.migrate(owners);
  return mesh;
}

// Points gathered from every rank onto every rank, in rank order.
struct GatheredPoints
{
  std::vector<Real> coords; // [total * dim], interleaved
  int total = 0;
};

// `local` (interleaved, `dim` values per point) gathered from every rank.
inline GatheredPoints GatherGlobalPoints(Omega_h::Mesh& mesh,
                                         const std::vector<Real>& local,
                                         int dim)
{
  GatheredPoints out;
  out.coords = pcms::detail::AllGatherVAllRanks(mesh.comm()->get_impl(), local);
  out.total = static_cast<int>(out.coords.size()) / dim;
  return out;
}

// Every owned element centroid in the decomposition.
inline GatheredPoints GatherOwnedCentroids(Omega_h::Mesh& mesh)
{
  const auto dim = mesh.dim();
  const auto owned = Omega_h::HostRead<Omega_h::I8>(mesh.owned(dim));
  const auto centroids =
    Omega_h::HostRead<Real>(pcms::utility::get_entity_centroids(mesh, dim));
  std::vector<Real> local;
  for (LO e = 0; e < mesh.nelems(); ++e) {
    if (owned[e] == 0) {
      continue;
    }
    for (int d = 0; d < dim; ++d) {
      local.push_back(centroids[e * dim + d]);
    }
  }
  return GatherGlobalPoints(mesh, local, dim);
}

// Every vertex of every owned element, so the points land on the faces and
// edges elements share with their neighbours.
inline GatheredPoints GatherOwnedElementVertices(Omega_h::Mesh& mesh)
{
  const auto dim = mesh.dim();
  const auto owned = Omega_h::HostRead<Omega_h::I8>(mesh.owned(dim));
  const auto verts = Omega_h::HostRead<LO>(mesh.ask_verts_of(dim));
  const auto coords = Omega_h::HostRead<Real>(mesh.coords());
  std::vector<Real> local;
  for (LO e = 0; e < mesh.nelems(); ++e) {
    if (owned[e] == 0) {
      continue;
    }
    for (int v = 0; v <= dim; ++v) {
      const LO vert = verts[e * (dim + 1) + v];
      for (int d = 0; d < dim; ++d) {
        local.push_back(coords[vert * dim + d]);
      }
    }
  }
  return GatherGlobalPoints(mesh, local, dim);
}

/// `values` tagged with `field`'s stored value basis: what a field's checked
/// setters and an evaluator's output expect. A Catch2-free counterpart of
/// `pcms::test::TagLike`.
template <typename T, typename MemorySpace, typename Layout>
pcms::ValueView<T, MemorySpace, Layout> TagLike(
  const pcms::Field<std::remove_const_t<T>>& field,
  pcms::Rank2View<T, MemorySpace, Layout> values)
{
  return {field.GetData().GetValueBasis(), values};
}

template <typename T>
pcms::ValueView<T, pcms::DeviceMemorySpace> TagLike(
  const pcms::Field<T>& field,
  Kokkos::View<T**, pcms::DeviceMemorySpace> values)
{
  return {field.GetData().GetValueBasis(), pcms::MakeRank2View(values)};
}

/// The values of every DOF holder of `field`, owned and ghost, in mesh order,
/// copied to the host. Field itself only exposes the owned values, so this
/// reads the backend's storage: the Omega_h tag of an OmegaHFieldData, or the
/// MeshFields backend.
template <typename T>
Kokkos::View<T**, pcms::HostMemorySpace> ValuesWithGhostsHost(
  const pcms::Field<T>& field)
{
  if (const auto* omega_h_data =
        dynamic_cast<const pcms::omega_h::OmegaHFieldData<T>*>(
          &field.GetData())) {
    const auto& layout = field.GetLayout();
    const auto nc = static_cast<size_t>(layout.GetNumComponents());
    // The values of every DOF holder are in the field's Omega_h tag.
    using TagValue = typename pcms::omega_h::OmegaHFieldData<T>::tag_value_type;
    const auto& geometry =
      dynamic_cast<const pcms::omega_h::OmegaHGeometry&>(*layout.GetGeometry());
    const auto tag =
      Omega_h::HostRead<TagValue>(geometry.GetMesh().get_array<TagValue>(
        layout.GetDOFHolderEntityDim(), omega_h_data->GetTagName()));
    const size_t n = static_cast<size_t>(tag.size()) / nc;
    Kokkos::View<T**, pcms::HostMemorySpace> host("values_with_ghosts_host", n,
                                                  nc);
    for (size_t i = 0; i < n; ++i) {
      for (size_t comp = 0; comp < nc; ++comp) {
        host(i, comp) = static_cast<T>(tag[i * nc + comp]);
      }
    }
    return host;
  }
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
  if (const auto* mesh_fields =
        dynamic_cast<const pcms::omega_h_meshfields::MeshFieldsFieldData<T>*>(
          &field.GetData())) {
    // The MeshFields backend stores every local entity; read it per entity
    // dimension, in the layout's dimension-block order.
    const auto& layout =
      dynamic_cast<const pcms::omega_h_meshfields::MeshFieldsAdapterLayout&>(
        field.GetLayout());
    auto& mesh = layout.GetMesh();
    const auto nodes_per_dim = layout.GetNodesPerDim();
    const auto nc = static_cast<size_t>(layout.GetNumComponents());
    size_t num_rows = 0;
    for (int dim = 0; dim <= mesh.dim(); ++dim) {
      num_rows += static_cast<size_t>(mesh.nents(dim)) *
                  static_cast<size_t>(nodes_per_dim[dim]);
    }
    Kokkos::View<T**, pcms::HostMemorySpace> host("values_with_ghosts_host",
                                                  num_rows, nc);
    size_t row = 0;
    for (int dim = 0; dim <= mesh.dim(); ++dim) {
      if (!nodes_per_dim[dim]) {
        continue;
      }
      const size_t rows = static_cast<size_t>(mesh.nents(dim)) *
                          static_cast<size_t>(nodes_per_dim[dim]);
      Kokkos::View<T*, pcms::DeviceMemorySpace> flat("backend_flat", rows * nc);
      mesh_fields->GetMeshFieldBackend()->GetData(
        pcms::Rank1View<T, pcms::DeviceMemorySpace>(flat.data(), rows * nc),
        nodes_per_dim[dim], nc, dim);
      const auto flat_h =
        Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), flat);
      for (size_t r = 0; r < rows; ++r) {
        for (size_t comp = 0; comp < nc; ++comp) {
          host(row + r, comp) = flat_h(r * nc + comp);
        }
      }
      row += rows;
    }
    return host;
  }
#endif
  throw std::runtime_error("ValuesWithGhostsHost: unsupported field data type");
}

// Per mesh vertex, ghosts included: whether this rank owns it. For an order-1
// layout, DOF holder i is mesh vertex i.
inline Omega_h::HostRead<Omega_h::I8> OwnedVerticesHost(Omega_h::Mesh& mesh)
{
  return Omega_h::HostRead<Omega_h::I8>(mesh.owned(0));
}

// The index of each owned vertex among the vertices with ghosts.
inline Kokkos::View<LO*, pcms::HostMemorySpace> OwnedIndicesHost(
  Omega_h::Mesh& mesh)
{
  const auto owned = OwnedVerticesHost(mesh);
  LO n_owned = 0;
  for (LO i = 0; i < owned.size(); ++i) {
    n_owned += owned[i] ? 1 : 0;
  }
  Kokkos::View<LO*, pcms::HostMemorySpace> indices("owned_indices", n_owned);
  LO next = 0;
  for (LO i = 0; i < owned.size(); ++i) {
    if (owned[i]) {
      indices(next++) = i;
    }
  }
  return indices;
}

/// @return a function linear in the coordinates x(d), a different one per
///         component
template <typename Coordinate>
KOKKOS_INLINE_FUNCTION Real Linear(const Coordinate& x, int dim, int c)
{
  Real value = 1.0 + c;
  for (int d = 0; d < dim; ++d) {
    value += (d + 1.0 + 0.5 * c) * x(d);
  }
  return value;
}

/// @return a function of `space` interpolating Linear
inline pcms::Function<Real> LinearField(const pcms::FunctionSpace& space)
{
  const auto linear =
    KOKKOS_LAMBDA(const pcms::AnalyticPoint& x, const pcms::AnalyticValue& v)
  {
    for (int c = 0; c < static_cast<int>(v.extent(0)); ++c) {
      v(c) = Linear(x, static_cast<int>(x.extent(0)), c);
    }
  };
  auto field = space.CreateFunction<Real>();
  pcms::Interpolate(linear, field);
  return field;
}

} // namespace distributed_test

#endif // PCMS_TEST_DISTRIBUTED_TEST_UTILS_HPP
