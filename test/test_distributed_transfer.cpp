// Transfers between two Omega_h meshes partitioned differently over the ranks,
// compared with the same transfers done on serial copies of the meshes. The
// field is nonlinear, so a value evaluated in the wrong element, by the wrong
// rank, or left stale differs from the serial one. Also checks the point
// mapping itself, and, with Kokkos Tools callbacks and PMPI wrappers, that an
// Apply neither searches nor routes.

#include "distributed_test_utils.hpp"

#include <mpi.h>

#include <Kokkos_Core.hpp>
#include <Omega_h_array.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <Omega_h_remotes.hpp>

#include "pcms/backends/omega_h/omega_h.hpp"
#include "pcms/backends/omega_h/omega_h_geometry.hpp"
#include "pcms/field/analytic_function.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/function_spaces.hpp"
#include "pcms/localization/distributed_localization.hpp"
#include "pcms/geometry/quadrature.hpp"
#include "pcms/transfer/constrained.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/transfer/l2_inner_product.hpp"
#include "pcms/transfer/projection.hpp"
#include "pcms/utility/coordinate_systems/cartesian.hpp"
#include "pcms/utility/detail/memory_spaces.hpp"
#include "pcms/utility/scope_guard.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <vector>

using pcms::LO;
using pcms::Real;

namespace
{

using Space = std::shared_ptr<const pcms::FunctionSpace>;
using Host2D = Kokkos::View<Real**, Kokkos::LayoutRight, pcms::HostMemorySpace>;
using Cells = std::array<LO, 3>;

// target values before Apply, so that a value Apply does not write shows
constexpr Real Unwritten = 1.0e300;
constexpr Real InterpolationTolerance = 1e-12;
// two mass-system solves to a relative residual of 1e-12
constexpr Real ProjectionTolerance = 1e-9;
constexpr std::array<Real, 4> Times{0.0, 0.35, 0.7, 1.05};

int failures = 0;

// The MPI calls by name, those on a watched communicator, and the Kokkos
// kernel labels while a Trace lives.
struct CallLog
{
  std::map<std::string, int> mpi;
  std::map<std::string, int> watched;
  std::set<std::string> kernels;
};

CallLog* tracing = nullptr;
MPI_Comm watched_comm = MPI_COMM_NULL;

void CountMPI(const char* name, MPI_Comm comm)
{
  if (tracing != nullptr) {
    ++tracing->mpi[name];
    if (comm == watched_comm) {
      ++tracing->watched[name];
    }
  }
}

void RecordKernel(const char* label, uint32_t /*device*/, uint64_t* id)
{
  if (tracing != nullptr) {
    tracing->kernels.insert(label);
  }
  *id = 0;
}

// Records into `log` while it lives: MPI calls through the PMPI wrappers
// below, kernels through Kokkos Tools callbacks (restored on destruction).
class Trace
{
public:
  explicit Trace(CallLog& log, MPI_Comm watched = MPI_COMM_NULL)
    : saved_(Kokkos::Tools::Experimental::get_callbacks())
  {
    watched_comm = watched;
    namespace tools = Kokkos::Tools::Experimental;
    tools::set_begin_parallel_for_callback(RecordKernel);
    tools::set_begin_parallel_reduce_callback(RecordKernel);
    tools::set_begin_parallel_scan_callback(RecordKernel);
    log = {};
    tracing = &log;
  }

  ~Trace()
  {
    tracing = nullptr;
    watched_comm = MPI_COMM_NULL;
    Kokkos::Tools::Experimental::set_callbacks(saved_);
  }

  Trace(const Trace&) = delete;
  Trace& operator=(const Trace&) = delete;

private:
  Kokkos::Tools::Experimental::EventSet saved_;
};

} // namespace

// PMPI wrappers: count the calls of PCMS, Omega_h and PETSc while tracing.
int MPI_Allreduce(const void* send, void* recv, int count, MPI_Datatype type,
                  MPI_Op op, MPI_Comm comm)
{
  CountMPI("Allreduce", comm);
  return PMPI_Allreduce(send, recv, count, type, op, comm);
}

int MPI_Reduce(const void* send, void* recv, int count, MPI_Datatype type,
               MPI_Op op, int root, MPI_Comm comm)
{
  CountMPI("Reduce", comm);
  return PMPI_Reduce(send, recv, count, type, op, root, comm);
}

int MPI_Exscan(const void* send, void* recv, int count, MPI_Datatype type,
               MPI_Op op, MPI_Comm comm)
{
  CountMPI("Exscan", comm);
  return PMPI_Exscan(send, recv, count, type, op, comm);
}

int MPI_Bcast(void* buffer, int count, MPI_Datatype type, int root,
              MPI_Comm comm)
{
  CountMPI("Bcast", comm);
  return PMPI_Bcast(buffer, count, type, root, comm);
}

int MPI_Barrier(MPI_Comm comm)
{
  CountMPI("Barrier", comm);
  return PMPI_Barrier(comm);
}

int MPI_Ibarrier(MPI_Comm comm, MPI_Request* request)
{
  CountMPI("Ibarrier", comm);
  return PMPI_Ibarrier(comm, request);
}

int MPI_Allgather(const void* send, int send_count, MPI_Datatype send_type,
                  void* recv, int recv_count, MPI_Datatype recv_type,
                  MPI_Comm comm)
{
  CountMPI("Allgather", comm);
  return PMPI_Allgather(send, send_count, send_type, recv, recv_count,
                        recv_type, comm);
}

int MPI_Allgatherv(const void* send, int send_count, MPI_Datatype send_type,
                   void* recv, const int recv_counts[], const int displs[],
                   MPI_Datatype recv_type, MPI_Comm comm)
{
  CountMPI("Allgatherv", comm);
  return PMPI_Allgatherv(send, send_count, send_type, recv, recv_counts, displs,
                         recv_type, comm);
}

int MPI_Alltoall(const void* send, int send_count, MPI_Datatype send_type,
                 void* recv, int recv_count, MPI_Datatype recv_type,
                 MPI_Comm comm)
{
  CountMPI("Alltoall", comm);
  return PMPI_Alltoall(send, send_count, send_type, recv, recv_count, recv_type,
                       comm);
}

int MPI_Alltoallv(const void* send, const int send_counts[],
                  const int send_displs[], MPI_Datatype send_type, void* recv,
                  const int recv_counts[], const int recv_displs[],
                  MPI_Datatype recv_type, MPI_Comm comm)
{
  CountMPI("Alltoallv", comm);
  return PMPI_Alltoallv(send, send_counts, send_displs, send_type, recv,
                        recv_counts, recv_displs, recv_type, comm);
}

int MPI_Send(const void* buffer, int count, MPI_Datatype type, int dest,
             int tag, MPI_Comm comm)
{
  CountMPI("Send", comm);
  return PMPI_Send(buffer, count, type, dest, tag, comm);
}

int MPI_Recv(void* buffer, int count, MPI_Datatype type, int source, int tag,
             MPI_Comm comm, MPI_Status* status)
{
  CountMPI("Recv", comm);
  return PMPI_Recv(buffer, count, type, source, tag, comm, status);
}

int MPI_Isend(const void* buffer, int count, MPI_Datatype type, int dest,
              int tag, MPI_Comm comm, MPI_Request* request)
{
  CountMPI("Isend", comm);
  return PMPI_Isend(buffer, count, type, dest, tag, comm, request);
}

int MPI_Issend(const void* buffer, int count, MPI_Datatype type, int dest,
               int tag, MPI_Comm comm, MPI_Request* request)
{
  CountMPI("Issend", comm);
  return PMPI_Issend(buffer, count, type, dest, tag, comm, request);
}

int MPI_Irecv(void* buffer, int count, MPI_Datatype type, int source, int tag,
              MPI_Comm comm, MPI_Request* request)
{
  CountMPI("Irecv", comm);
  return PMPI_Irecv(buffer, count, type, source, tag, comm, request);
}

namespace
{

int Rank()
{
  int rank = -1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  return rank;
}

int Size()
{
  int size = 1;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  return size;
}

void Check(bool condition, const std::string& what)
{
  if (!condition) {
    ++failures;
    std::fprintf(stderr, "[rank %d] check failed: %s\n", Rank(), what.c_str());
  }
}

Real MaxOverRanks(Real local)
{
  Real global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  return global;
}

long long SumOverRanks(long long local)
{
  long long global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  return global;
}

// smooth, nonlinear in space and not separable in time
KOKKOS_INLINE_FUNCTION Real F(const pcms::AnalyticPoint& x, Real t)
{
  constexpr Real Pi = std::numbers::pi;
  Real value = Kokkos::sin(Pi * x(0) * (1 + t)) * Kokkos::cos(Pi * x(1)) +
               x(0) * x(0) * x(0) * t;
  if (x.extent(0) == 3) {
    value = value * Kokkos::cos(0.5 * Pi * x(2)) + x(1) * x(2) * x(2) * t;
  }
  return value;
}

// F at time t
struct FAt
{
  Real t = 0;

  KOKKOS_FUNCTION Real operator()(const pcms::AnalyticPoint& x) const
  {
    return F(x, t);
  }
};

enum class Partition
{
  Block,
  BlockShift,
  Interleaved,
  Reversed,
  // by columns of x: alike on meshes whose cells per axis are multiples of
  // Columns, so nested meshes are partitioned alike
  Strips,
  // a serial copy on every rank
  Replicated
};

constexpr int Columns = 4;

const char* PartitionName(Partition partition)
{
  switch (partition) {
    case Partition::Block: return "block";
    case Partition::BlockShift: return "block shift";
    case Partition::Interleaved: return "interleaved";
    case Partition::Reversed: return "reversed";
    case Partition::Strips: return "strips";
    case Partition::Replicated: return "replicated";
  }
  return "";
}

Omega_h::Mesh BuildBox(Omega_h::CommPtr comm, int dim, const Cells& cells)
{
  return Omega_h::build_box(comm, OMEGA_H_SIMPLEX, 1.0, 1.0,
                            dim == 3 ? 1.0 : 0.0, cells[0], cells[1],
                            dim == 3 ? cells[2] : 0);
}

// The elements of the serial box `serial` that `partition` gives this rank.
std::vector<LO> PartElements(Omega_h::Mesh& serial, Partition partition,
                             int rank, int nranks)
{
  const LO total = serial.nelems();
  std::vector<LO> elements;
  if (partition == Partition::Interleaved) {
    for (LO e = rank; e < total; e += nranks) {
      elements.push_back(e);
    }
  } else if (partition == Partition::Strips) {
    const int dim = serial.dim();
    const Omega_h::HostRead<Real> coords(serial.coords());
    const Omega_h::HostRead<LO> verts(serial.ask_elem_verts());
    for (LO e = 0; e < total; ++e) {
      Real x = 0;
      for (int j = 0; j <= dim; ++j) {
        x += coords[verts[e * (dim + 1) + j] * dim] / (dim + 1);
      }
      const int column = static_cast<int>(x * Columns);
      if (column * nranks / Columns == rank) {
        elements.push_back(e);
      }
    }
  } else {
    const int block = partition == Partition::Block        ? rank
                      : partition == Partition::BlockShift ? (rank + 1) % nranks
                                                           : nranks - 1 - rank;
    for (LO e = block * total / nranks; e < (block + 1) * total / nranks; ++e) {
      elements.push_back(e);
    }
  }
  return elements;
}

// The box built on rank 0 and migrated so that each rank owns the elements
// `partition` gives it.
Omega_h::Mesh BuildPartitionedBox(Omega_h::Library& library, int dim,
                                  const Cells& cells, Partition partition)
{
  if (partition == Partition::Replicated) {
    return BuildBox(library.self(), dim, cells);
  }
  const auto world = library.world();
  auto serial = BuildBox(library.self(), dim, cells);
  const auto elements =
    PartElements(serial, partition, world->rank(), world->size());
  Omega_h::Mesh mesh(&library);
  if (world->rank() == 0) {
    mesh = std::move(serial);
  }
  mesh.set_comm(world);
  // the elements this rank will own, by their current rank (0) and index
  const auto count = static_cast<LO>(elements.size());
  Omega_h::HostWrite<Omega_h::LO> indices(count);
  for (LO i = 0; i < count; ++i) {
    indices[i] = elements[static_cast<size_t>(i)];
  }
  Omega_h::Remotes owners(Omega_h::Write<Omega_h::I32>(count, 0),
                          indices.write());
  mesh.migrate(owners);
  return mesh;
}

struct SpaceKind
{
  int order;
  pcms::LagrangeBackend backend;
  const char* name;
};

// the MeshFields evaluators are 2D only
std::vector<SpaceKind> SpaceKinds(int dim)
{
  std::vector<SpaceKind> kinds{
    {1, pcms::LagrangeBackend::OmegaH, "Omega_h P1"}};
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
  if (dim != 2) {
    return kinds;
  }
  kinds.push_back({1, pcms::LagrangeBackend::MeshFields, "MeshFields P1"});
  kinds.push_back({2, pcms::LagrangeBackend::MeshFields, "MeshFields P2"});
#endif
  return kinds;
}

Space MakeSpace(Omega_h::Mesh& mesh, const SpaceKind& kind)
{
  auto geometry = pcms::omega_h::CreateGeometry(
    mesh, pcms::csys::CreateCartesian(mesh.dim()));
  return pcms::CreateLagrangeSpace(
    std::move(geometry), kind.order, 1,
    pcms::LagrangeOptions{.backend = kind.backend});
}

// Coordinates, as a Rank2View on the device, on the host.
template <typename Coordinates>
Host2D ToHost(const Coordinates& coords)
{
  const auto n = static_cast<int64_t>(coords.extent(0));
  const auto dim = static_cast<int64_t>(coords.extent(1));
  Kokkos::View<Real**, pcms::DeviceMemorySpace> device("holder_coordinates", n,
                                                       dim);
  Kokkos::parallel_for(
    "HolderCoordinates",
    Kokkos::MDRangePolicy<pcms::DefaultExecutionSpace, Kokkos::Rank<2>>(
      {0, 0}, {n, dim}),
    KOKKOS_LAMBDA(const int64_t i, const int64_t d) {
      device(i, d) = coords(i, d);
    });
  const auto mirror =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace{}, device);
  Host2D host("holder_coordinates_host", n, dim);
  for (int64_t i = 0; i < n; ++i) {
    for (int64_t d = 0; d < dim; ++d) {
      host(i, d) = mirror(i, d);
    }
  }
  return host;
}

// The coordinates of the owned DOF holders of `space` on the host.
Host2D HolderCoordinates(const pcms::FunctionSpace& space)
{
  return ToHost(space.GetLayout()->GetDOFHolderCoordinates().GetValues());
}

Kokkos::View<Real**, pcms::DeviceMemorySpace> ToDevice(const Host2D& host)
{
  Kokkos::View<Real**, pcms::DeviceMemorySpace> device("points", host.extent(0),
                                                       host.extent(1));
  const auto mirror = Kokkos::create_mirror_view(device);
  for (size_t i = 0; i < host.extent(0); ++i) {
    for (size_t d = 0; d < host.extent(1); ++d) {
      mirror(i, d) = host(i, d);
    }
  }
  Kokkos::deep_copy(device, mirror);
  return device;
}

void SetOwned(pcms::Field<Real>& field, const Host2D& values)
{
  field.SetDOFHolderDataHost(pcms::ValueView<const Real, pcms::HostMemorySpace>(
    field.GetData().GetValueBasis(), pcms::MakeConstRank2View(values)));
}

void SetUnwritten(pcms::Field<Real>& field)
{
  Host2D values("unwritten", field.GetLayout().GetNumDofHolder(), 1);
  Kokkos::deep_copy(values, Unwritten);
  SetOwned(field, values);
}

std::vector<Real> OwnedValues(const pcms::Field<Real>& field)
{
  const auto values = field.GetDOFHolderDataHost().GetValues();
  std::vector<Real> out(values.extent(0));
  for (size_t i = 0; i < out.size(); ++i) {
    out[i] = values(i, 0);
  }
  return out;
}

using HolderKey = std::array<long long, 3>;

HolderKey KeyOf(const Host2D& holders, size_t i)
{
  HolderKey key{0, 0, 0};
  for (size_t d = 0; d < holders.extent(1); ++d) {
    key[d] = std::llround(holders(i, d) * 1e7);
  }
  return key;
}

// Per owned holder of the distributed target, its index among the holders of
// the serial target; -1 if no serial holder has its coordinates.
std::vector<LO> MatchHolders(const Host2D& distributed, const Host2D& serial)
{
  std::map<HolderKey, LO> index;
  for (size_t i = 0; i < serial.extent(0); ++i) {
    index.emplace(KeyOf(serial, i), static_cast<LO>(i));
  }
  std::vector<LO> match(distributed.extent(0), -1);
  for (size_t i = 0; i < distributed.extent(0); ++i) {
    const auto it = index.find(KeyOf(distributed, i));
    if (it == index.end()) {
      continue;
    }
    bool same = true;
    for (size_t d = 0; d < distributed.extent(1); ++d) {
      same =
        same && std::abs(distributed(i, d) - serial(it->second, d)) < 1e-12;
    }
    match[i] = same ? it->second : -1;
  }
  return match;
}

// Max over the ranks of |distributed - serial| at the owned holders, and the
// number of holders without a serial counterpart.
struct Comparison
{
  Real max_error = 0;
  long long unmatched = 0;
};

Comparison Compare(const std::vector<Real>& distributed,
                   const std::vector<Real>& serial,
                   const std::vector<LO>& match)
{
  Comparison comparison;
  long long unmatched = 0;
  Real error = 0;
  for (size_t i = 0; i < distributed.size(); ++i) {
    if (match[i] < 0) {
      ++unmatched;
      continue;
    }
    const Real difference =
      std::abs(distributed[i] - serial[static_cast<size_t>(match[i])]);
    error = std::isfinite(difference) ? std::max(error, difference)
                                      : std::numeric_limits<Real>::infinity();
  }
  comparison.max_error = MaxOverRanks(error);
  comparison.unmatched = SumOverRanks(unmatched);
  return comparison;
}

// The L2 distance of the functions of `space` from those of `f_space`, by a
// rule of order 2 (every kind has one)
pcms::L2Integral ErrorToF(std::shared_ptr<const pcms::FunctionSpace> space,
                          std::shared_ptr<const pcms::FunctionSpace> f_space)
{
  auto quadrature =
    pcms::CreateGaussQuadrature(space->GetLayout()->GetGeometry(), 2);
  return pcms::L2Integral(std::move(space), std::move(f_space),
                          std::move(quadrature));
}

// The binding of the target holders on the source's geometry, as an
// interpolator binds them: points routed to other ranks, and points no rank
// found, summed over the ranks.
struct Routing
{
  std::shared_ptr<const pcms::BoundPoints> bound;
  long long routed = 0;
  long long missing = 0;
};

Routing RoutingOf(const Space& source, const Space& target)
{
  const auto bound =
    source->GetGeometry()->Bind(target->GetDOFHolderCoordinates(),
                                pcms::DOFHolderOwners(*target->GetLayout()));
  const auto* distributed =
    dynamic_cast<const pcms::localization::DistributedBinding*>(bound.get());
  const long long routed =
    distributed != nullptr
      ? static_cast<long long>(
          distributed->Localization().routing.remote_rows.extent(0))
      : 0;
  return {
    bound, SumOverRanks(routed),
    SumOverRanks(static_cast<long long>(bound->MissingPoints().extent(0)))};
}

template <typename T>
std::vector<T> HostCopy(
  const Kokkos::View<const T*, pcms::DeviceMemorySpace>& v)
{
  const auto mirror =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace{}, v);
  return std::vector<T>(mirror.data(), mirror.data() + mirror.extent(0));
}

// The largest distance of a found point of `bound`, an Omega_h binding on
// `mesh`, from its barycentric reconstruction on the entity it is bound to,
// and the largest negative barycentric coordinate on that entity.
template <int Dim>
Real OffEntity(Omega_h::Mesh& mesh, const pcms::BoundPoints& bound)
{
  const auto& binding =
    dynamic_cast<const pcms::detail::OmegaHMeshBinding&>(bound);
  const auto results = Kokkos::create_mirror_view_and_copy(
    pcms::HostMemorySpace{}, binding.Results<Dim>());
  const auto points = ToHost(bound.LocatedPoints().GetValues());
  const Omega_h::HostRead<Real> coords(mesh.coords());
  std::array<Omega_h::HostRead<LO>, Dim + 1> verts_of;
  for (int d = 1; d <= Dim; ++d) {
    verts_of[d] = Omega_h::HostRead<LO>(mesh.ask_verts_of(d));
  }
  Real off = 0;
  for (const LO i : HostCopy(bound.FoundPoints())) {
    const auto& result = results(i);
    const int d = static_cast<int>(result.dimensionality);
    const LO entity = result.EntityId();
    std::array<Real, Dim + 1> w{1};
    for (int j = 0; j < d; ++j) {
      w[j + 1] = result.parametric[j];
      w[0] -= w[j + 1];
    }
    std::array<Real, Dim> x{};
    for (int j = 0; j <= d; ++j) {
      const LO v = d == 0 ? entity : verts_of[d][entity * (d + 1) + j];
      off = std::max(off, -w[j]);
      for (int a = 0; a < Dim; ++a) {
        x[a] += w[j] * coords[v * Dim + a];
      }
    }
    for (int a = 0; a < Dim; ++a) {
      off = std::max(off, std::abs(x[a] - points(i, a)));
    }
  }
  return off;
}

// Each point a rank evaluates lies on the source entity it is bound to, each
// target holder is evaluated by exactly one rank, and what each rank expects
// from another is what that one answers for it.
void CheckMapping(Omega_h::Mesh& source_mesh, const Routing& routing,
                  const std::string& name)
{
  const auto& bound = *routing.bound;
  const auto* distributed =
    dynamic_cast<const pcms::localization::DistributedBinding*>(&bound);
  const auto& evaluated =
    distributed != nullptr ? *distributed->Localization().evaluated : bound;
  const Real off = source_mesh.dim() == 2
                     ? OffEntity<2>(source_mesh, evaluated)
                     : OffEntity<3>(source_mesh, evaluated);
  Check(MaxOverRanks(off) <= 1e-12,
        name + ": each evaluated point lies on its source entity");
  Check(evaluated.MissingPoints().extent(0) == 0,
        name + ": each point a rank evaluates is found there");
  std::vector<int> times(static_cast<size_t>(bound.NumPoints()), 0);
  if (distributed != nullptr) {
    const auto& routing = distributed->Localization().routing;
    for (const auto& rows : {routing.here_rows, routing.remote_rows}) {
      for (const LO i : HostCopy<LO>(rows)) {
        ++times[static_cast<size_t>(i)];
      }
    }
    if (routing.routed) {
      const auto& accepted = routing.accepted_counts;
      std::vector<int> answered(accepted.size(), 0);
      MPI_Alltoall(accepted.data(), 1, MPI_INT, answered.data(), 1, MPI_INT,
                   routing.comm);
      Check(answered == routing.remote_counts,
            name + ": each rank answers for the points routed to it");
      Check(evaluated.NumPoints() ==
              static_cast<LO>(routing.here_rows.extent(0)) +
                std::accumulate(accepted.begin(), accepted.end(), LO{0}),
            name + ": a rank evaluates its own points and those it accepted");
    }
  } else {
    for (const LO i : HostCopy(bound.FoundPoints())) {
      ++times[static_cast<size_t>(i)];
    }
  }
  Check(std::ranges::all_of(times, [](int n) { return n == 1; }),
        name + ": each target holder is evaluated once");
}

// Per point of `bound`, an Omega_h binding on `mesh`, the global id and
// dimension of the entity it is found on, as id * 4 + dimension; -1 if
// missing.
template <int Dim>
std::vector<long long> EntityCodes(Omega_h::Mesh& mesh,
                                   const pcms::BoundPoints& bound)
{
  const auto& binding =
    dynamic_cast<const pcms::detail::OmegaHMeshBinding&>(bound);
  const auto results = Kokkos::create_mirror_view_and_copy(
    pcms::HostMemorySpace{}, binding.Results<Dim>());
  std::array<Omega_h::HostRead<Omega_h::GO>, Dim + 1> globals;
  for (int d = 0; d <= Dim; ++d) {
    globals[d] = Omega_h::HostRead<Omega_h::GO>(mesh.globals(d));
  }
  std::vector<long long> codes(static_cast<size_t>(bound.NumPoints()), -1);
  for (const LO i : HostCopy(bound.FoundPoints())) {
    const int d = static_cast<int>(results(i).dimensionality);
    codes[static_cast<size_t>(i)] = globals[d][results(i).EntityId()] * 4 + d;
  }
  return codes;
}

// Every rank binds every serial source and target holder on its own part
// alone (hints naming the source's geometry): a point that several ranks
// find, on an interface of their parts, is on the same entity on each.
void CheckInterfaces(Omega_h::Mesh& source_mesh, const Space& source,
                     const Host2D& source_holders, const Host2D& target_holders,
                     const std::string& name)
{
  const auto n =
    static_cast<LO>(source_holders.extent(0) + target_holders.extent(0));
  Host2D points("interface_points", n, source_holders.extent(1));
  for (LO i = 0; i < n; ++i) {
    const auto k = static_cast<size_t>(i);
    for (size_t d = 0; d < points.extent(1); ++d) {
      points(k, d) = k < source_holders.extent(0)
                       ? source_holders(k, d)
                       : target_holders(k - source_holders.extent(0), d);
    }
  }
  const auto geometry = source->GetGeometry();
  const auto device = ToDevice(points);
  const auto bound = geometry->Bind(
    pcms::CoordinateView<pcms::DeviceMemorySpace>(
      geometry->GetCoordinateSystem(), pcms::MakeConstRank2View(device)),
    pcms::OwnerHints{geometry, source_mesh.dim(),
                     Kokkos::View<LO*, pcms::DeviceMemorySpace>("hints", n)},
    {pcms::OutOfBoundsMode::FILL, 0.0});
  auto low = source_mesh.dim() == 2 ? EntityCodes<2>(source_mesh, *bound)
                                    : EntityCodes<3>(source_mesh, *bound);
  auto high = low;
  std::vector<int> finders(low.size(), 0);
  for (size_t i = 0; i < low.size(); ++i) {
    finders[i] = low[i] < 0 ? 0 : 1;
    low[i] = low[i] < 0 ? std::numeric_limits<long long>::max() : low[i];
  }
  const int count = static_cast<int>(low.size());
  const auto low_here = low;
  const auto high_here = high;
  const auto finders_here = finders;
  MPI_Allreduce(low_here.data(), low.data(), count, MPI_LONG_LONG, MPI_MIN,
                MPI_COMM_WORLD);
  MPI_Allreduce(high_here.data(), high.data(), count, MPI_LONG_LONG, MPI_MAX,
                MPI_COMM_WORLD);
  MPI_Allreduce(finders_here.data(), finders.data(), count, MPI_INT, MPI_SUM,
                MPI_COMM_WORLD);
  long long shared = 0;
  long long differing = 0;
  long long missing = 0;
  for (size_t i = 0; i < low.size(); ++i) {
    missing += finders[i] == 0 ? 1 : 0;
    shared += finders[i] > 1 ? 1 : 0;
    differing += finders[i] > 0 && low[i] != high[i] ? 1 : 0;
  }
  Check(missing == 0, name + ": some rank finds each point");
  Check(differing == 0,
        name + ": the ranks sharing an interface point find the same entity");
  if (Size() > 1) {
    Check(shared > 0, name + ": some points lie on interfaces");
  }
  if (Rank() == 0) {
    std::printf("interfaces    %-84s points on several ranks %lld, on "
                "different entities %lld\n",
                name.c_str(), shared, differing);
  }
}

// Pseudo-random in [0, 1) by position: its P1 interpolant is linear on each
// element but far from linear across elements, so a value from a wrong
// element is off by O(1).
Real Rough(const Real* x, int dim)
{
  std::uint64_t h = 1469598103934665603ULL;
  for (int d = 0; d < dim; ++d) {
    h = (h ^ static_cast<std::uint64_t>(std::llround(x[d] * 1e7))) *
        1099511628211ULL;
  }
  return static_cast<Real>(h % 1000) / 1000;
}

// The barycentric coordinates of `x` in the simplex of vertices `v` of
// `coords`, by Cramer's rule.
std::array<Real, 4> Barycentric(const Omega_h::HostRead<Real>& coords,
                                const LO* v, int dim, const Real* x)
{
  // 3x3 also in 2D, the third axis the identity
  std::array<std::array<Real, 3>, 3> m{};
  std::array<Real, 3> b{};
  m[2][2] = 1;
  for (int d = 0; d < dim; ++d) {
    for (int j = 0; j < dim; ++j) {
      m[d][j] = coords[v[j + 1] * dim + d] - coords[v[0] * dim + d];
    }
    b[d] = x[d] - coords[v[0] * dim + d];
  }
  const auto det = [](const std::array<std::array<Real, 3>, 3>& a) {
    return a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) -
           a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) +
           a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
  };
  const Real volume = det(m);
  std::array<Real, 4> w{1};
  for (int j = 0; j < dim; ++j) {
    auto mj = m;
    for (int d = 0; d < 3; ++d) {
      mj[d][j] = b[d];
    }
    w[j + 1] = det(mj) / volume;
    w[0] -= w[j + 1];
  }
  return w;
}

// The P1 interpolant of Rough on the serial `mesh` at `x`, from the first
// element that contains x, by brute force.
Real P1OfRough(Omega_h::Mesh& mesh, const Real* x)
{
  const int dim = mesh.dim();
  const Omega_h::HostRead<Real> coords(mesh.coords());
  const Omega_h::HostRead<LO> verts(mesh.ask_elem_verts());
  for (LO e = 0; e < mesh.nelems(); ++e) {
    const LO* v = verts.data() + static_cast<std::ptrdiff_t>(e) * (dim + 1);
    const auto w = Barycentric(coords, v, dim, x);
    if (*std::min_element(w.begin(), w.begin() + dim + 1) >= -1e-12) {
      Real value = 0;
      for (int j = 0; j <= dim; ++j) {
        value +=
          w[j] *
          Rough(coords.data() + static_cast<std::ptrdiff_t>(v[j]) * dim, dim);
      }
      return value;
    }
  }
  return std::numeric_limits<Real>::quiet_NaN();
}

// Kernels of a bind: the point search, the routing, the bound points' setup.
bool IsBindKernel(const std::string& label)
{
  return std::ranges::any_of(
    std::array{"GridPointSearch", "BoxLocalization::", "pcms::localization::",
               "OmegaHGeometry::Select", "BoundPoints::", "FoundFlags",
               "ElementsOf", "CheckEntityIds"},
    [&](const char* prefix) { return label.starts_with(prefix); });
}

int Calls(const CallLog& log, const std::string& name)
{
  const auto it = log.mpi.find(name);
  return it == log.mpi.end() ? 0 : it->second;
}

std::string Format(const std::map<std::string, int>& calls)
{
  std::string out;
  for (const auto& [name, count] : calls) {
    out += " " + name + ":" + std::to_string(count);
  }
  return out.empty() ? " none" : out;
}

// The routing collectives of a bind
constexpr std::array<const char*, 3> RoutingCalls{"Alltoall", "Allgather",
                                                  "Allgatherv"};

// An operator's creation searches with a kernel (on some rank, if `searched`)
// and, on the source's communicator, routes the points if `routed`, else
// makes no routing call; it never gathers the ranks' boxes again.
void CheckCreation(const CallLog& create, bool routed, bool searched,
                   const std::string& name)
{
  const bool search_kernel =
    std::ranges::any_of(create.kernels, [](const std::string& label) {
      return label.starts_with("GridPointSearch");
    });
  if (searched) {
    Check(SumOverRanks(search_kernel ? 1 : 0) > 0,
          name + ": the creation runs the point search");
  }
  const auto on_source = [&](const char* call) {
    return create.watched.contains(call);
  };
  if (routed) {
    Check(on_source("Alltoall") && on_source("Alltoallv") &&
            !on_source("Allgather"),
          name +
            ": the creation routes the points, MPI calls on the "
            "source's communicator:" +
            Format(create.watched));
  } else {
    Check(!on_source("Alltoallv") &&
            std::ranges::none_of(RoutingCalls, on_source),
          name +
            ": the creation routes nothing, MPI calls on the source's "
            "communicator:" +
            Format(create.watched));
  }
}

// An Apply runs no kernel of a bind and no routing collective.
void CheckApply(const CallLog& apply, const std::string& name)
{
  for (const auto& label : apply.kernels) {
    Check(!IsBindKernel(label), name + ": Apply runs bind kernel " + label);
  }
  for (const char* call : RoutingCalls) {
    Check(Calls(apply, call) == 0, name + ": Apply makes no " + call +
                                     ", MPI calls:" + Format(apply.mpi));
  }
}

struct TransferCase
{
  int dim;
  Cells source_cells;
  Partition source_partition;
  Cells target_cells;
  Partition target_partition;
  // the target mesh refines the source mesh
  bool nested;
};

std::string CaseName(const TransferCase& c, const SpaceKind& kind)
{
  const auto cells = [&](const Cells& n) {
    std::string s = std::to_string(n[0]) + "x" + std::to_string(n[1]);
    return c.dim == 3 ? s + "x" + std::to_string(n[2]) : s;
  };
  return std::to_string(c.dim) + "D " + kind.name + " " +
         cells(c.source_cells) + " (" + PartitionName(c.source_partition) +
         ") -> " + cells(c.target_cells) + " (" +
         PartitionName(c.target_partition) + ")" + (c.nested ? " nested" : "");
}

// The meshes and spaces of a case, partitioned and serial.
struct CaseSetup
{
  CaseSetup(Omega_h::Library& library, const TransferCase& c,
            const SpaceKind& kind)
    : source_mesh(BuildPartitionedBox(library, c.dim, c.source_cells,
                                      c.source_partition)),
      target_mesh(BuildPartitionedBox(library, c.dim, c.target_cells,
                                      c.target_partition)),
      serial_source_mesh(BuildBox(library.self(), c.dim, c.source_cells)),
      serial_target_mesh(BuildBox(library.self(), c.dim, c.target_cells)),
      source(MakeSpace(source_mesh, kind)),
      target(MakeSpace(target_mesh, kind)),
      serial_source(MakeSpace(serial_source_mesh, kind)),
      serial_target(MakeSpace(serial_target_mesh, kind)),
      source_holders(HolderCoordinates(*source)),
      target_holders(HolderCoordinates(*target)),
      serial_source_holders(HolderCoordinates(*serial_source)),
      serial_target_holders(HolderCoordinates(*serial_target)),
      match(MatchHolders(target_holders, serial_target_holders)),
      source_order(kind.order),
      local(c.source_partition == Partition::Replicated ||
            (c.source_partition == Partition::Strips &&
             c.target_partition == Partition::Strips)),
      same_mesh(c.source_cells == c.target_cells)
  {
  }

  CaseSetup(const CaseSetup&) = delete;
  CaseSetup& operator=(const CaseSetup&) = delete;

  Omega_h::Mesh source_mesh;
  Omega_h::Mesh target_mesh;
  Omega_h::Mesh serial_source_mesh;
  Omega_h::Mesh serial_target_mesh;
  Space source;
  Space target;
  Space serial_source;
  Space serial_target;
  Host2D source_holders;
  Host2D target_holders;
  Host2D serial_source_holders;
  Host2D serial_target_holders;
  // per owned target holder, the serial target holder at its coordinates
  std::vector<LO> match;
  int source_order;
  // each rank's source part covers its target part: nothing is routed
  bool local;
  bool same_mesh;
};

// Interpolation of F at several times, each Apply after new source values,
// against the serial interpolation; each Apply only evaluates and exchanges
// the values, adding no MPI call but the value exchange to the target's
// write. Then of a field P1 on the source mesh, exactly.
void CheckInterpolation(CaseSetup& setup, const std::string& name)
{
  const Routing routing = RoutingOf(setup.source, setup.target);
  Check(routing.missing == 0, name + ": every target holder is found");
  const bool routed = routing.routed > 0;
  Check(routed == (Size() > 1 && !setup.local),
        name + (setup.local ? ": no target holder is routed"
                            : ": some target holders are routed"));
  CheckMapping(setup.source_mesh, routing, name);

  MPI_Barrier(MPI_COMM_WORLD);
  double start = MPI_Wtime();
  CallLog create_log;
  const auto interpolator = [&] {
    const Trace trace(create_log, setup.source_mesh.comm()->get_impl());
    return pcms::CreateInterpolator<Real>(setup.source, setup.target);
  }();
  const double create_time = MaxOverRanks(MPI_Wtime() - start);
  CheckCreation(create_log, routed,
                MaxOverRanks(static_cast<Real>(setup.target_holders.extent(
                  0))) > pcms::detail::SmallHostBatchSize,
                name);
  const auto serial_interpolator =
    pcms::CreateInterpolator<Real>(setup.serial_source, setup.serial_target);
  // F, its time set each step, and the interpolators setting the sources
  const auto f_space =
    pcms::CreateAnalyticSpace(setup.source->GetCoordinateSystem());
  auto f = f_space->CreateFunction(FAt{});
  const auto set_source = pcms::CreateInterpolator<Real>(f_space, setup.source);
  const auto set_serial_source =
    pcms::CreateInterpolator<Real>(f_space, setup.serial_source);
  const auto error_to_f_of = ErrorToF(setup.target, f_space);

  auto source = setup.source->CreateFunction<Real>("source");
  auto target = setup.target->CreateFunction<Real>("target");
  auto serial_source = setup.serial_source->CreateFunction<Real>("source");
  auto serial_target = setup.serial_target->CreateFunction<Real>("target");
  Real max_error = 0;
  Real max_f = 1;
  Real error_to_f = 0;
  long long unmatched = 0;
  double apply_time = 0;
  std::vector<Real> previous;
  for (const Real t : Times) {
    pcms::AnalyticFunctor<FAt>(f).t = t;
    set_source->Apply(f, source);
    set_serial_source->Apply(f, serial_source);
    SetUnwritten(target);
    SetUnwritten(serial_target);
    MPI_Barrier(MPI_COMM_WORLD);
    start = MPI_Wtime();
    CallLog apply_log;
    {
      const Trace trace(apply_log, setup.source_mesh.comm()->get_impl());
      interpolator->Apply(source, target);
    }
    apply_time = std::max(apply_time, MaxOverRanks(MPI_Wtime() - start));
    CheckApply(apply_log, name);
    // on the source's communicator, the value exchange; elsewhere the
    // messages of the target's ghost sync
    const std::map<std::string, int> exchange{{"Alltoallv", 1}};
    Check(apply_log.watched == (routed ? exchange : decltype(exchange){}),
          name + ": Apply's MPI calls on the source's communicator are" +
            Format(apply_log.watched));
    Check(std::ranges::all_of(apply_log.mpi,
                              [&](const auto& call) {
                                return call.first == "Isend" ||
                                       call.first == "Irecv" ||
                                       apply_log.watched.contains(call.first);
                              }) &&
            (Size() > 1 || apply_log.mpi.empty()),
          name +
            ": Apply's other MPI calls are messages:" + Format(apply_log.mpi));
    serial_interpolator->Apply(serial_source, serial_target);
    const auto values = OwnedValues(target);
    const auto serial_values = OwnedValues(serial_target);
    const auto comparison = Compare(values, serial_values, setup.match);
    for (const Real v : serial_values) {
      max_f = std::max(max_f, std::abs(v));
    }
    max_error = std::max(max_error, comparison.max_error);
    unmatched = std::max(unmatched, comparison.unmatched);
    error_to_f = std::max(error_to_f, error_to_f_of.NormDifference(target, f));
    // the values of this step, not of the previous one
    if (t != Times.front()) {
      Real changed = 0;
      for (size_t i = 0; i < values.size(); ++i) {
        changed = std::max(changed, std::abs(values[i] - previous[i]));
      }
      Check(MaxOverRanks(changed) > 1e-3,
            name + ": new source values change the target");
    }
    previous = values;
  }
  const Real tolerance = InterpolationTolerance * max_f;
  Check(unmatched == 0,
        name + ": every target holder has a serial counterpart");
  if (!(max_error <= tolerance) && Rank() == 0) {
    std::fprintf(stderr, "%s: interpolation differs from serial by %.3e\n",
                 name.c_str(), max_error);
  }
  Check(max_error <= tolerance,
        name + ": interpolation agrees with the serial interpolation");
  // the field is not reproduced exactly, so a wrong element shows
  if (!setup.same_mesh) {
    Check(error_to_f > 1e3 * tolerance,
          name + ": the interpolation error of F is not negligible");
  }
  Real exact_error = 0;
  if (setup.source_order == 1) {
    const int dim = static_cast<int>(setup.source_holders.extent(1));
    Host2D rough("rough", setup.source_holders.extent(0), 1);
    for (size_t i = 0; i < rough.extent(0); ++i) {
      rough(i, 0) = Rough(&setup.source_holders(i, 0), dim);
    }
    SetOwned(source, rough);
    SetUnwritten(target);
    interpolator->Apply(source, target);
    const auto values = OwnedValues(target);
    Real error = 0;
    for (size_t i = 0; i < values.size(); ++i) {
      const Real difference =
        std::abs(values[i] - P1OfRough(setup.serial_source_mesh,
                                       &setup.target_holders(i, 0)));
      error = std::isfinite(difference) ? std::max(error, difference)
                                        : std::numeric_limits<Real>::infinity();
    }
    exact_error = MaxOverRanks(error);
    Check(exact_error <= InterpolationTolerance,
          name + ": interpolates a field P1 on the source mesh exactly");
  }
  if (Rank() == 0) {
    std::printf("interpolation %-84s routed %6lld  |d-s| %.1e  |s-F| %.1e  "
                "|P1| %.1e  create %.3fs apply %.4fs\n",
                name.c_str(), routing.routed, max_error, error_to_f,
                exact_error, create_time, apply_time);
  }
}

#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
// the right-hand side quadrature of a projection
enum class Rule
{
  Gauss,
  MonteCarlo,
  ControlVariate,
  SampledMass,
  CrossFit
};

const char* RuleName(Rule rule)
{
  switch (rule) {
    case Rule::Gauss: return "Gauss";
    case Rule::MonteCarlo: return "Monte Carlo";
    case Rule::ControlVariate: return "control variate";
    case Rule::SampledMass: return "sampled mass";
    case Rule::CrossFit: return "cross fit";
  }
  return "";
}

// Monte Carlo samples depend only on the seed and the cell's global id, so
// the partitioned and the serial meshes draw the same samples
constexpr int SamplesPerCell = 8;
constexpr std::uint64_t Seed = 20261206;

std::unique_ptr<pcms::TransferOperator<Real>> MakePlainProjection(
  const Space& source, const Space& target, Rule rule)
{
  if (rule == Rule::Gauss) {
    // the Gauss rules of Omega_h geometries go up to degree 2, below the
    // degree 3 a P2 source asks for
    if (source->ReproducedPolynomialDegree() > 1) {
      return pcms::CreateProjection(source, target,
                                    {.integration = target->GetQuadrature()});
    }
    return pcms::CreateProjection(source, target);
  }
  const pcms::MonteCarlo samples{SamplesPerCell, Seed};
  pcms::ProjectionOptions options{.integration = samples};
  if (rule == Rule::MonteCarlo) {
    options.control_variate = pcms::NoControlVariate{};
  } else if (rule == Rule::SampledMass) {
    options.mass.integration = samples;
  } else if (rule == Rule::CrossFit) {
    options.control_variate = pcms::CrossFit{};
  }
  return pcms::CreateProjection(source, target, options);
}

// the projection constrained to the moments of the target's order, for a
// source with the rule of its integrals
std::unique_ptr<pcms::TransferOperator<Real>> MakeProjection(
  const Space& source, const Space& target, Rule rule)
{
  auto projection = MakePlainProjection(source, target, rule);
  // MeshFields has no order-4 rule for the natural quadrature of P2
  if (source->ReproducedPolynomialDegree() > 1) {
    return projection;
  }
  return pcms::CreateConstrained(std::move(projection), {pcms::Moments{}});
}

// The L2 projection of F against the serial projection, and the integral it
// conserves.
void CheckProjection(CaseSetup& setup, bool nested, Rule rule,
                     const std::string& case_name)
{
  const auto name = case_name + " -> Omega_h P1, " + RuleName(rule);
  // the target evaluator needs a transpose, which only Omega_h P1 has
  const SpaceKind p1{1, pcms::LagrangeBackend::OmegaH, "Omega_h P1"};
  const auto target_space = MakeSpace(setup.target_mesh, p1);
  const auto serial_target_space = MakeSpace(setup.serial_target_mesh, p1);
  const auto match = MatchHolders(HolderCoordinates(*target_space),
                                  HolderCoordinates(*serial_target_space));
  MPI_Barrier(MPI_COMM_WORLD);
  double start = MPI_Wtime();
  CallLog create_log;
  const auto projection = [&] {
    const Trace trace(create_log, setup.source_mesh.comm()->get_impl());
    return MakeProjection(setup.source, target_space, rule);
  }();
  const double create_time = MaxOverRanks(MPI_Wtime() - start);
  const bool routed = Size() > 1 && !setup.local;
  CheckCreation(create_log, routed, true, name);
  const auto serial_projection =
    MakeProjection(setup.serial_source, serial_target_space, rule);
  // MeshFields has no order-4 rule for the natural quadrature of P2
  std::optional<pcms::L2Integral> source_integral;
  if (setup.source_order == 1) {
    source_integral.emplace(setup.source);
  }
  const pcms::L2Integral target_integral(target_space);
  const pcms::L2Integral serial_target_integral(serial_target_space);
  // F, its time set each step, and the interpolators setting the sources
  const auto f_space =
    pcms::CreateAnalyticSpace(setup.source->GetCoordinateSystem());
  auto f = f_space->CreateFunction(FAt{});
  const auto set_source = pcms::CreateInterpolator<Real>(f_space, setup.source);
  const auto set_serial_source =
    pcms::CreateInterpolator<Real>(f_space, setup.serial_source);

  auto source = setup.source->CreateFunction<Real>("source");
  auto target = target_space->CreateFunction<Real>("target");
  auto serial_source = setup.serial_source->CreateFunction<Real>("source");
  auto serial_target = serial_target_space->CreateFunction<Real>("target");
  Real max_error = 0;
  Real max_value = 1;
  Real conservation = 0;
  Real moment_error = 0;
  Real serial_integral_error = 0;
  long long unmatched = 0;
  double apply_time = 0;
  for (const Real t : {Times[1], Times[3]}) {
    pcms::AnalyticFunctor<FAt>(f).t = t;
    set_source->Apply(f, source);
    set_serial_source->Apply(f, serial_source);
    SetUnwritten(target);
    SetUnwritten(serial_target);
    MPI_Barrier(MPI_COMM_WORLD);
    start = MPI_Wtime();
    CallLog apply_log;
    {
      const Trace trace(apply_log, setup.source_mesh.comm()->get_impl());
      projection->Apply(source, target);
    }
    apply_time = std::max(apply_time, MaxOverRanks(MPI_Wtime() - start));
    CheckApply(apply_log, name);
    Check(apply_log.watched.contains("Alltoallv") == routed,
          name + ": Apply exchanges values only if routed, MPI calls:" +
            Format(apply_log.mpi));
    serial_projection->Apply(serial_source, serial_target);
    const auto values = OwnedValues(target);
    const auto serial_values = OwnedValues(serial_target);
    const auto comparison = Compare(values, serial_values, match);
    max_error = std::max(max_error, comparison.max_error);
    unmatched = std::max(unmatched, comparison.unmatched);
    for (const Real v : serial_values) {
      max_value = std::max(max_value, std::abs(v));
    }
    const Real integral = target_integral.Apply(target);
    if (source_integral) {
      moment_error = std::max(moment_error, pcms::MomentError(source, target));
      const Real expected = source_integral->Apply(source);
      conservation = std::max(conservation, std::abs(integral - expected));
    }
    serial_integral_error = std::max(
      serial_integral_error,
      std::abs(integral - serial_target_integral.Apply(serial_target)));
  }
  const Real tolerance = ProjectionTolerance * max_value;
  Check(unmatched == 0,
        name + ": every target holder has a serial counterpart");
  if (!(max_error <= tolerance) && Rank() == 0) {
    std::fprintf(stderr, "%s: projection differs from serial by %.3e\n",
                 name.c_str(), max_error);
  }
  Check(max_error <= tolerance,
        name + ": projection agrees with the serial projection");
  Check(serial_integral_error <= ProjectionTolerance,
        name + ": the projected integral equals the serial one");
  // the moments of the target's order, by the constraint
  if (source_integral) {
    Check(moment_error <= 1e-12 * max_value,
          name + ": the 0th and 1st moments are exact");
  }
  // a source polynomial on each target element: its integral is conserved
  if (nested && source_integral && rule == Rule::Gauss) {
    Check(conservation <= ProjectionTolerance,
          name + ": projection conserves the integral");
  }
  // the moments of the last step across the two partitions, the degree-2
  // monomials interpolated on the target (exact for both quadratures),
  // against serial
  if (source_integral && rule == Rule::Gauss) {
    const auto distributed =
      pcms::MomentResiduals(source, target, pcms::Moments{2});
    const auto serial_moments =
      pcms::MomentResiduals(serial_source, serial_target, pcms::Moments{2});
    const auto residuals = distributed.residuals.GetValues();
    const auto serial = serial_moments.residuals.GetValues();
    Real difference = 0;
    for (LO k = 0; k < residuals.extent(0); ++k) {
      difference =
        std::max(difference, std::abs(residuals(k, 0) - serial(k, 0)));
    }
    Check(difference <= tolerance,
          name + ": the moment residuals equal the serial ones");
  }
  if (Rank() == 0) {
    std::printf("projection    %-84s |d-s| %.1e  |dI| %.1e  |dM| %.1e  "
                "create %.3fs apply %.4fs\n",
                name.c_str(), max_error, conservation, moment_error,
                create_time, apply_time);
  }
}
#endif

void RunCase(Omega_h::Library& library, const TransferCase& c)
{
  for (const auto& kind : SpaceKinds(c.dim)) {
    const auto name = CaseName(c, kind);
    CaseSetup setup(library, c, kind);
    CheckInterfaces(setup.source_mesh, setup.source,
                    setup.serial_source_holders, setup.serial_target_holders,
                    name);
    CheckInterpolation(setup, name);
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
    for (const Rule rule : {Rule::Gauss, Rule::MonteCarlo, Rule::ControlVariate,
                            Rule::SampledMass, Rule::CrossFit}) {
      CheckProjection(setup, c.nested, rule, name);
    }
    // a moving least squares cross fit on a partitioned target
    if (Size() > 1 && kind.backend == pcms::LagrangeBackend::OmegaH) {
      bool thrown = false;
      try {
        (void)pcms::CreateProjection(
          setup.source, setup.target,
          {.integration = pcms::MonteCarlo{SamplesPerCell, Seed},
           .control_variate = pcms::CrossFit{.mls_degree = 1}});
      } catch (const pcms::pcms_error&) {
        thrown = true;
      }
      Check(thrown, name + ": a moving least squares cross fit throws on a "
                           "partitioned target");
    }
#endif
  }
}

} // namespace

int main(int argc, char** argv)
{
  try {
    MPI_Init(&argc, &argv);
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    {
      // PETSc, for the assembled mass solves on one rank
      const pcms::ScopeGuard guard(argc, argv);
      Omega_h::Library library(&argc, &argv);
      using enum Partition;
      const std::vector<TransferCase> cases{
        {2, {16, 16, 0}, Block, {32, 32, 0}, BlockShift, true},
        {2, {16, 16, 0}, Interleaved, {32, 32, 0}, Reversed, true},
        {2, {40, 40, 0}, Block, {27, 33, 0}, Interleaved, false},
        {2, {27, 33, 0}, Reversed, {40, 40, 0}, BlockShift, false},
        {3, {4, 4, 4}, Block, {8, 8, 8}, BlockShift, true},
        {3, {4, 4, 4}, Interleaved, {8, 8, 8}, Reversed, true},
        {3, {7, 7, 7}, Block, {5, 6, 4}, Interleaved, false},
        // partitioned alike: nothing routed
        {2, {16, 16, 0}, Strips, {16, 16, 0}, Strips, true},
        {2, {16, 16, 0}, Strips, {32, 32, 0}, Strips, true},
        {3, {4, 4, 4}, Strips, {8, 8, 8}, Strips, true},
        // a serial source on every rank: a local transfer
        {2, {16, 16, 0}, Replicated, {32, 32, 0}, Block, true},
        {3, {7, 7, 7}, Replicated, {5, 6, 4}, Interleaved, false},
      };
      for (const auto& c : cases) {
        RunCase(library, c);
      }
    }
    const long long total = SumOverRanks(static_cast<long long>(failures));
    if (Rank() == 0) {
      std::printf("distributed transfer test on %d ranks: %lld failed checks\n",
                  Size(), total);
    }
    MPI_Finalize();
    return total == 0 ? 0 : 1;
  } catch (const std::exception& e) {
    distributed_test::AbortAllRanks(e.what());
  } catch (...) {
    distributed_test::AbortAllRanks("unknown exception");
  }
}
