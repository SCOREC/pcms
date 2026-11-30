// Functions added by a client and, in ApplicationComm::Setup, matched with
// the server's of the same name or rebuilt on the server from the client's
// description.
//
// usage: test_coupler_setup <server|client> <BP4|SST> <1to1|server2>
//
// 1to1: the client adds a BOUT++-shaped pressure P on an index grid embedded
// in a torus wedge, an odd physical vector B on it, and a P0 function on a
// plain grid with an overlap mask. The server adds the same P0 function and
// rebuilds P and B, checks what it receives, interpolates P onto a grid of its
// own and sends back twice the values. server2: the server has two ranks, so
// Setup refuses to rebuild P on every rank of both sides.

#include "pcms/backends/uniform_grid/geometry.hpp"
#include "pcms/coupler/coupler.hpp"
#include "pcms/field/embedding.hpp"
#include "pcms/field/function_spaces.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/utility/coordinate_systems/cartesian.hpp"
#include "pcms/utility/coordinate_systems/cylindrical.hpp"
#include "pcms/utility/coordinate_systems/parameter.hpp"
#include <Kokkos_Core.hpp>
#include <mpi.h>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <numeric>
#include <string>
#include <vector>

namespace
{

using pcms::Real;

constexpr int Nx = 4;
constexpr int Ny = 32;
constexpr int Nz = 4;
constexpr Real Period = 2 * std::numbers::pi_v<Real> / 5;
constexpr Real R0 = 3.0;

[[noreturn]] void Fail(const std::string& message)
{
  std::cerr << "FAILED: " << message << '\n';
  std::exit(EXIT_FAILURE);
}

void Require(bool condition, const std::string& message)
{
  if (!condition) {
    Fail(message);
  }
}

Real F(Real r, Real z)
{
  return 1.0 + 2.0 * r + 3.0 * z;
}

/// (R, phi, Z) of the index point (x, y, z): x radial, y poloidal, z toroidal
std::array<Real, 3> Position(Real x, Real y, Real z)
{
  const Real rho = 0.5 + 0.1 * x;
  const Real theta = 2 * std::numbers::pi_v<Real> * y / Ny;
  return {R0 + rho * std::cos(theta), z * Period / Nz, rho * std::sin(theta)};
}

/// The coordinates of the DOF holders, on the host.
std::vector<std::array<Real, 3>> Holders(
  pcms::CoordinateView<pcms::DeviceMemorySpace> coordinates)
{
  const auto coords = coordinates.GetValues();
  const int dim = static_cast<int>(coords.extent(1));
  Kokkos::View<Real**, pcms::DeviceMemorySpace> staged(
    "coords", coords.extent(0), coords.extent(1));
  Kokkos::parallel_for(
    Kokkos::RangePolicy<pcms::DeviceMemorySpace::execution_space>(
      0, coords.extent(0)),
    KOKKOS_LAMBDA(int i) {
      for (int d = 0; d < dim; ++d) {
        staged(i, d) = coords(i, d);
      }
    });
  const auto host =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace(), staged);
  std::vector<std::array<Real, 3>> result(host.extent(0));
  for (std::size_t i = 0; i < host.extent(0); ++i) {
    for (int d = 0; d < dim; ++d) {
      result[i][d] = host(i, d);
    }
  }
  return result;
}

std::vector<Real> Values(const pcms::Field<Real>& field)
{
  const auto values = field.GetDOFHolderDataHost().GetValues();
  std::vector<Real> result;
  for (std::size_t i = 0; i < values.extent(0); ++i) {
    for (std::size_t j = 0; j < values.extent(1); ++j) {
      result.push_back(values(i, j));
    }
  }
  return result;
}

void SetValues(pcms::Field<Real>& field, std::vector<Real> values)
{
  const auto components =
    static_cast<std::size_t>(field.GetLayout().GetNumComponents());
  field.SetDOFHolderDataHost(pcms::ValueView<const Real, pcms::HostMemorySpace>(
    field.GetData().GetValueBasis(),
    pcms::Rank2View<const Real, pcms::HostMemorySpace>(
      values.data(), values.size() / components, components)));
}

std::vector<Real> Twice(std::vector<Real> values)
{
  for (auto& v : values) {
    v *= 2;
  }
  return values;
}

/// The P0 function of the plain grid, the same on both sides.
pcms::Function<Real> GridP0()
{
  const auto grid = pcms::uniform_grid::CreateGeometry(
    pcms::UniformGrid<2>{
      .edge_length = {1.0, 1.0}, .bot_left = {0.0, 0.0}, .divisions = {6, 5}},
    pcms::csys::CreateCartesian(2));
  return pcms::CreateLagrangeSpace(grid, 0, 1, {.layout_name = "grid_p0"})
    ->CreateFunction<Real>("grid_p0");
}

/// Whether the P0 holder at `x` is in the client's overlap.
bool InOverlap(const std::array<Real, 3>& x)
{
  return x[0] < 0.5;
}

const pcms::ValueBasis OddVector{.scaling = pcms::ComponentScaling::Physical,
                                 .variance = pcms::values::Vector,
                                 .parity = pcms::Parity::Odd};

/// Runs Setup, which must throw on every rank in the server2 case.
/// @return whether to go on with the exchange
bool Setup(pcms::ApplicationComm& app, bool refused, const std::string& side)
{
  try {
    app.Setup();
  } catch (const pcms::pcms_error& e) {
    const std::string what = e.what();
    Require(refused && what.find("one rank each") != std::string::npos,
            side + ": unexpected refusal: " + what);
    return false;
  }
  Require(!refused, side + ": Setup must refuse a server of two ranks");
  return true;
}

void Client(redev::TransportType transport, const adios2::Params& params,
            bool refused)
{
  // the index grid: y and z periodic translations
  const auto index = pcms::csys::CreateParameterSystem(
    "bout_index", 3, {{1, static_cast<Real>(Ny)}, {2, static_cast<Real>(Nz)}});
  const auto grid = pcms::uniform_grid::CreateGeometry(
    pcms::UniformGrid<3>{.edge_length = {Nx, Ny, Nz},
                         .bot_left = {0.0, 0.0, 0.0},
                         .divisions = {Nx, Ny, Nz}},
    index);
  const auto cover = [&](int components) {
    return pcms::CreateLagrangeSpace(grid, 1, components,
                                     {.identify_seams = false});
  };
  // the position and the given volume on the cover
  auto position =
    std::make_shared<pcms::Function<Real>>(cover(3)->CreateFunction<Real>(
      "position", pcms::ValueBasis::Coordinates(
                    pcms::csys::CreateCylindricalRThetaZ(Period))));
  auto volume =
    std::make_shared<pcms::Function<Real>>(cover(1)->CreateFunction<Real>("J"));
  std::vector<Real> xs;
  std::vector<Real> js;
  for (const auto& h :
       Holders(position->GetLayout().GetDOFHolderCoordinates())) {
    const auto x = Position(h[0], h[1], h[2]);
    xs.insert(xs.end(), x.begin(), x.end());
    js.push_back((0.5 + 0.1 * h[0]) * x[0]);
  }
  SetValues(*position, xs);
  SetValues(*volume, js);
  const auto embedded =
    pcms::CreateEmbeddedGeometry(grid, position, {.volume = volume});

  auto p =
    pcms::CreateEmbeddedSpace(
      embedded,
      pcms::CreateLagrangeSpace(grid, 1, 1, {.layout_name = "bout_p"}))
      ->CreateFunction<Real>({.name = "P", .duality = pcms::Duality::Primal});
  auto b = pcms::CreateEmbeddedSpace(
             embedded,
             pcms::CreateLagrangeSpace(grid, 1, 3, {.layout_name = "bout_b"}))
             ->CreateFunction<Real>("B", OddVector);
  auto q = GridP0();
  std::vector<Real> values;
  for (const auto& x : Holders(p.GetSpace().GetDOFHolderCoordinates())) {
    values.push_back(F(x[0], x[2]));
  }
  SetValues(p, values);
  values.resize(3 * static_cast<std::size_t>(b.GetLayout().GetNumDofHolder()));
  std::iota(values.begin(), values.end(), 1.0);
  SetValues(b, values);
  values.clear();
  const auto q_holders = Holders(q.GetLayout().GetDOFHolderCoordinates());
  Kokkos::View<bool*, pcms::HostMemorySpace> overlap("overlap",
                                                     q_holders.size());
  for (std::size_t i = 0; i < q_holders.size(); ++i) {
    values.push_back(F(q_holders[i][0], q_holders[i][1]));
    overlap(i) = InOverlap(q_holders[i]);
  }
  SetValues(q, values);
  const auto sent_p = Values(p);
  const auto sent_b = Values(b);
  const auto sent_q = Values(q);

  pcms::CouplerComm coupler("setup_client", MPI_COMM_WORLD, false, {});
  auto* app = coupler.AddApplication("setup_app", "", transport, params);
  app->SetLayoutOverlapMask(
    "grid_p0", std::make_unique<pcms::OverlapMask>(q_holders.size(), overlap));
  auto hp = app->AddFunction(std::move(p));
  auto hb = app->AddFunction(std::move(b));
  auto hq = app->AddFunction(std::move(q));
  if (!Setup(*app, refused, "client")) {
    return;
  }
  app->SendPhase([&]() {
    hp.Send();
    hb.Send();
    hq.Send();
  });
  app->ReceivePhase([&]() {
    hp.Receive();
    hb.Receive();
    hq.Receive();
  });

  Require(Values(hp.GetFunction()) == Twice(sent_p),
          "client: P after the round trip");
  Require(Values(hb.GetFunction()) == Twice(sent_b),
          "client: B after the round trip");
  const auto received_q = Values(hq.GetFunction());
  for (std::size_t i = 0; i < q_holders.size(); ++i) {
    Require(received_q[i] == (InOverlap(q_holders[i]) ? 2 : 1) * sent_q[i],
            "client: the P0 function after the round trip");
  }
  std::cerr << "client passed\n";
}

void Server(redev::TransportType transport, const adios2::Params& params,
            bool refused)
{
  int size = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  std::vector<int> ranks(size);
  std::iota(ranks.begin(), ranks.end(), 0);
  std::vector<Real> cuts =
    size == 1 ? std::vector<Real>{0.0} : std::vector<Real>{0.0, 0.5};
  pcms::CouplerComm coupler("setup_server", MPI_COMM_WORLD, true,
                            redev::Partition{redev::RCBPtn{2, ranks, cuts}});
  auto* app = coupler.AddApplication("setup_app", "", transport, params);
  app->AddFunction(GridP0());
  if (!Setup(*app, refused, "server")) {
    return;
  }

  // P and B are rebuilt: the server built no space for them
  auto hp = app->GetFunctionHandle<Real>("P");
  auto hb = app->GetFunctionHandle<Real>("B");
  auto hq = app->GetFunctionHandle<Real>("grid_p0");
  const auto& basis = hb.GetFunction().GetData().GetValueBasis();
  Require(basis.scaling == OddVector.scaling &&
            basis.variance == OddVector.variance &&
            basis.parity == pcms::Parity::Odd &&
            basis.system->Kind() == "cylindrical_rthetaz",
          "server: the basis of B");
  Require(hp.GetFunction().GetMetadata().duality == pcms::Duality::Primal,
          "server: the duality of P");
  Require(hp.GetSpace().GetGeometry() == hb.GetSpace().GetGeometry(),
          "server: P and B share the rebuilt embedded geometry");
  app->ReceivePhase([&]() {
    hp.Receive();
    hb.Receive();
    hq.Receive();
  });

  const auto p_values = Values(hp.GetFunction());
  const auto p_holders = Holders(hp.GetSpace().GetDOFHolderCoordinates());
  for (std::size_t i = 0; i < p_holders.size(); ++i) {
    Require(std::abs(p_values[i] - F(p_holders[i][0], p_holders[i][2])) < 1e-12,
            "server: P at its holders");
  }
  const auto q_values = Values(hq.GetFunction());
  const auto q_holders =
    Holders(hq.GetFunction().GetLayout().GetDOFHolderCoordinates());
  for (std::size_t i = 0; i < q_holders.size(); ++i) {
    const auto& x = q_holders[i];
    Require(q_values[i] == (InOverlap(x) ? F(x[0], x[1]) : 0.0),
            "server: the P0 function holds the overlap's values");
  }

  // a task of the server: interpolate P onto a grid of its own in the wedge,
  // across the seam of the poloidal angle
  const auto target_space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(
      pcms::UniformGrid<3>{.edge_length = {0.2, 0.2, 0.2},
                           .bot_left = {3.55, 0.05, -0.1},
                           .divisions = {2, 2, 2}},
      pcms::csys::CreateCylindricalRThetaZ(Period)),
    1, 1);
  auto target = target_space->CreateFunction<Real>("target");
  pcms::CreateInterpolator<Real>(hp.GetSpacePtr(), target_space)
    ->Apply(hp.GetFunction(), target);
  const auto interpolated = Values(target);
  const auto target_holders =
    Holders(target_space->GetLayout()->GetDOFHolderCoordinates());
  for (std::size_t i = 0; i < target_holders.size(); ++i) {
    const auto& x = target_holders[i];
    Require(std::abs(interpolated[i] - F(x[0], x[2])) < 0.05,
            "server: P interpolated onto the server's grid");
  }

  SetValues(hp.GetFunction(), Twice(p_values));
  SetValues(hb.GetFunction(), Twice(Values(hb.GetFunction())));
  SetValues(hq.GetFunction(), Twice(q_values));
  app->SendPhase([&]() {
    hp.Send();
    hb.Send();
    hq.Send();
  });
  std::cerr << "server passed\n";
}

} // namespace

int main(int argc, char** argv)
{
  MPI_Init(&argc, &argv);
  int status = EXIT_SUCCESS;
  {
    Kokkos::ScopeGuard kokkos(argc, argv);
    if (argc != 4) {
      std::cerr << "usage: " << argv[0]
                << " <server|client> <BP4|SST> <1to1|server2>\n";
      status = EXIT_FAILURE;
    } else {
      const std::string role = argv[1];
      const std::string engine = argv[2];
      const bool refused = std::string(argv[3]) == "server2";
      const auto transport =
        engine == "SST" ? redev::TransportType::SST : redev::TransportType::BP4;
      // SST: speculative preload off works around ADIOS2 issue 5249
      const adios2::Params params =
        engine == "SST"
          ? adios2::Params{{"OpenTimeoutSecs", "60"},
                           {"SpeculativePreloadMode", "OFF"}}
          : adios2::Params{{"Streaming", "On"},
                           {"OpenTimeoutSecs", "60"},
                           {"BeginStepPollingFrequencySecs", "0.05"}};
      try {
        if (role == "server") {
          Server(transport, params, refused);
        } else {
          Client(transport, params, refused);
        }
      } catch (const std::exception& e) {
        Fail(std::string("exception: ") + e.what());
      }
    }
  }
  MPI_Finalize();
  return status;
}
