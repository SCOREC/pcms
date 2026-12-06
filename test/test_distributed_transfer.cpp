// Transfers between two Omega_h meshes partitioned differently over the ranks,
// compared with the same transfers done on serial copies of the meshes. The
// field is nonlinear, so a value evaluated in the wrong element, by the wrong
// rank, or left stale differs from the serial one.

#include "distributed_test_utils.hpp"

#include <mpi.h>

#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <Omega_h_remotes.hpp>

#include "pcms/backends/omega_h/omega_h.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/function_spaces.hpp"
#include "pcms/geometry/distributed_geometry.hpp"
#include "pcms/geometry/quadrature.hpp"
#include "pcms/transfer/detail/projection.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/transfer/l2_inner_product.hpp"
#include "pcms/transfer/projection.hpp"
#include "pcms/utility/coordinate_systems/cartesian.hpp"
#include "pcms/utility/scope_guard.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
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
Real F(const Real* x, int dim, Real t)
{
  constexpr Real Pi = std::numbers::pi;
  Real value = std::sin(Pi * x[0] * (1 + t)) * std::cos(Pi * x[1]) +
               x[0] * x[0] * x[0] * t;
  if (dim == 3) {
    value = value * std::cos(0.5 * Pi * x[2]) + x[1] * x[2] * x[2] * t;
  }
  return value;
}

enum class Partition
{
  Block,
  BlockShift,
  Interleaved,
  Reversed
};

const char* PartitionName(Partition partition)
{
  switch (partition) {
    case Partition::Block: return "block";
    case Partition::BlockShift: return "block shift";
    case Partition::Interleaved: return "interleaved";
    case Partition::Reversed: return "reversed";
  }
  return "";
}

Omega_h::Mesh BuildBox(Omega_h::CommPtr comm, int dim, const Cells& cells)
{
  return Omega_h::build_box(comm, OMEGA_H_SIMPLEX, 1.0, 1.0,
                            dim == 3 ? 1.0 : 0.0, cells[0], cells[1],
                            dim == 3 ? cells[2] : 0);
}

// The box built on rank 0 and migrated so that each rank owns the elements
// `partition` gives it.
Omega_h::Mesh BuildPartitionedBox(Omega_h::Library& library, int dim,
                                  const Cells& cells, Partition partition)
{
  const auto world = library.world();
  Omega_h::Mesh mesh(&library);
  if (world->rank() == 0) {
    mesh = BuildBox(library.self(), dim, cells);
  }
  mesh.set_comm(world);
  LO total = mesh.nelems();
  world->bcast(total);
  const int nranks = world->size();
  const int rank = world->rank();
  LO first = 0;
  LO count = 0;
  LO stride = 1;
  if (partition == Partition::Interleaved) {
    first = rank;
    count = rank < total ? (total - rank + nranks - 1) / nranks : 0;
    stride = nranks;
  } else {
    const int block = partition == Partition::Block        ? rank
                      : partition == Partition::BlockShift ? (rank + 1) % nranks
                                                           : nranks - 1 - rank;
    first = block * total / nranks;
    count = (block + 1) * total / nranks - first;
  }
  // the elements this rank will own, by their current rank (0) and index
  Omega_h::Remotes owners(Omega_h::Write<Omega_h::I32>(count, 0),
                          Omega_h::Write<Omega_h::LO>(count, first, stride));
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

// The coordinates of the owned DOF holders of `space` on the host.
Host2D HolderCoordinates(const pcms::FunctionSpace& space)
{
  const auto coords = space.GetLayout()->GetDOFHolderCoordinates().GetValues();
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

void SetOwned(pcms::Field<Real>& field, const Host2D& values)
{
  field.SetDOFHolderDataHost(pcms::ValueView<const Real, pcms::HostMemorySpace>(
    field.GetData().GetValueBasis(), pcms::MakeConstRank2View(values)));
}

// F at time t at the owned DOF holders, then the ghost copies.
void SetF(pcms::Field<Real>& field, const Host2D& holders, Real t)
{
  const int dim = static_cast<int>(holders.extent(1));
  Host2D values("f", holders.extent(0), 1);
  for (size_t i = 0; i < holders.extent(0); ++i) {
    values(i, 0) = F(&holders(i, 0), dim, t);
  }
  SetOwned(field, values);
  field.Synchronize();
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

// Max over the ranks of |field - F(t)| at the owned holders.
Real ErrorToF(const std::vector<Real>& values, const Host2D& holders, Real t)
{
  const int dim = static_cast<int>(holders.extent(1));
  Real error = 0;
  for (size_t i = 0; i < values.size(); ++i) {
    error = std::max(error, std::abs(values[i] - F(&holders(i, 0), dim, t)));
  }
  return MaxOverRanks(error);
}

// The routing of the target holders by the source's geometry: points routed
// to other ranks, and points no rank found, summed over the ranks.
struct Routing
{
  long long routed = 0;
  long long missing = 0;
};

Routing RoutingOf(const Space& source, const Space& target)
{
  const auto bound =
    source->GetGeometry()->Bind(target->GetDOFHolderCoordinates(),
                                pcms::DOFHolderOwners(*target->GetLayout()));
  const auto distributed =
    std::dynamic_pointer_cast<const pcms::DistributedBinding>(bound);
  const long long routed =
    distributed != nullptr
      ? static_cast<long long>(distributed->RemoteRows().extent(0))
      : 0;
  return {SumOverRanks(routed), SumOverRanks(static_cast<long long>(
                                  bound->MissingPoints().extent(0)))};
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
      match(MatchHolders(target_holders, HolderCoordinates(*serial_target))),
      source_order(kind.order)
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
  // per owned target holder, the serial target holder at its coordinates
  std::vector<LO> match;
  int source_order;
};

// Interpolation of F at several times, each Apply after new source values,
// against the serial interpolation.
void CheckInterpolation(const CaseSetup& setup, const std::string& name)
{
  const Routing routing = RoutingOf(setup.source, setup.target);
  Check(routing.missing == 0, name + ": every target holder is found");
  if (Size() > 1) {
    Check(routing.routed > 0, name + ": some target holders are routed");
  }

  MPI_Barrier(MPI_COMM_WORLD);
  double start = MPI_Wtime();
  const auto interpolator =
    pcms::CreateInterpolator<Real>(setup.source, setup.target);
  const double create_time = MaxOverRanks(MPI_Wtime() - start);
  const auto serial_interpolator =
    pcms::CreateInterpolator<Real>(setup.serial_source, setup.serial_target);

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
    SetF(source, setup.source_holders, t);
    SetF(serial_source, setup.serial_source_holders, t);
    SetUnwritten(target);
    SetUnwritten(serial_target);
    MPI_Barrier(MPI_COMM_WORLD);
    start = MPI_Wtime();
    interpolator->Apply(source, target);
    apply_time = std::max(apply_time, MaxOverRanks(MPI_Wtime() - start));
    serial_interpolator->Apply(serial_source, serial_target);
    const auto values = OwnedValues(target);
    const auto serial_values = OwnedValues(serial_target);
    const auto comparison = Compare(values, serial_values, setup.match);
    for (const Real v : serial_values) {
      max_f = std::max(max_f, std::abs(v));
    }
    max_error = std::max(max_error, comparison.max_error);
    unmatched = std::max(unmatched, comparison.unmatched);
    error_to_f =
      std::max(error_to_f, ErrorToF(values, setup.target_holders, t));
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
  Check(error_to_f > 1e3 * tolerance,
        name + ": the interpolation error of F is not negligible");
  if (Rank() == 0) {
    std::printf("interpolation %-84s routed %6lld  |d-s| %.1e  |s-F| %.1e  "
                "create %.3fs apply %.4fs\n",
                name.c_str(), routing.routed, max_error, error_to_f,
                create_time, apply_time);
  }
}

#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
// the right-hand side quadrature of a projection
enum class Rule
{
  Gauss,
  MonteCarlo,
  ControlVariate
};

const char* RuleName(Rule rule)
{
  switch (rule) {
    case Rule::Gauss: return "Gauss";
    case Rule::MonteCarlo: return "Monte Carlo";
    case Rule::ControlVariate: return "control variate";
  }
  return "";
}

// Monte Carlo samples depend only on the seed and the cell's global id, so
// the partitioned and the serial meshes draw the same samples
constexpr int SamplesPerCell = 8;
constexpr std::uint64_t Seed = 20261206;

std::unique_ptr<pcms::TransferOperator<Real>> MakeProjection(
  const Space& source, const Space& target, Rule rule)
{
  if (rule == Rule::Gauss) {
    return pcms::CreateProjection(source, target);
  }
  return pcms::detail::CreateProjection(
    source, target,
    {.quadrature = pcms::CreateMonteCarloQuadrature(target->GetGeometry(),
                                                    SamplesPerCell, Seed),
     .control_variate = rule == Rule::ControlVariate});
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
  const auto projection = MakeProjection(setup.source, target_space, rule);
  const double create_time = MaxOverRanks(MPI_Wtime() - start);
  const auto serial_projection =
    MakeProjection(setup.serial_source, serial_target_space, rule);
  // MeshFields has no order-4 rule for the natural quadrature of P2
  std::optional<pcms::L2Integral> source_integral;
  if (setup.source_order == 1) {
    source_integral.emplace(setup.source);
  }
  const pcms::L2Integral target_integral(target_space);
  const pcms::L2Integral serial_target_integral(serial_target_space);

  auto source = setup.source->CreateFunction<Real>("source");
  auto target = target_space->CreateFunction<Real>("target");
  auto serial_source = setup.serial_source->CreateFunction<Real>("source");
  auto serial_target = serial_target_space->CreateFunction<Real>("target");
  Real max_error = 0;
  Real max_value = 1;
  Real conservation = 0;
  Real serial_integral_error = 0;
  long long unmatched = 0;
  double apply_time = 0;
  for (const Real t : {Times[1], Times[3]}) {
    SetF(source, setup.source_holders, t);
    SetF(serial_source, setup.serial_source_holders, t);
    SetUnwritten(target);
    SetUnwritten(serial_target);
    MPI_Barrier(MPI_COMM_WORLD);
    start = MPI_Wtime();
    projection->Apply(source, target);
    apply_time = std::max(apply_time, MaxOverRanks(MPI_Wtime() - start));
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
  // a source polynomial on each target element: its integral is conserved
  if (nested && source_integral && rule == Rule::Gauss) {
    Check(conservation <= ProjectionTolerance,
          name + ": projection conserves the integral");
  }
  if (Rank() == 0) {
    std::printf("projection    %-84s |d-s| %.1e  |dI| %.1e  create %.3fs "
                "apply %.4fs\n",
                name.c_str(), max_error, conservation, create_time, apply_time);
  }
}
#endif

void RunCase(Omega_h::Library& library, const TransferCase& c)
{
  for (const auto& kind : SpaceKinds(c.dim)) {
    const auto name = CaseName(c, kind);
    CaseSetup setup(library, c, kind);
    CheckInterpolation(setup, name);
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
    for (const Rule rule :
         {Rule::Gauss, Rule::MonteCarlo, Rule::ControlVariate}) {
      CheckProjection(setup, c.nested, rule, name);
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
