// client-server, the client: a code with a field on a uniform grid that a
// coupling server transfers for it.
//
// Two programs run side by side: this client and server.cpp, each its own
// MPI job, connected through the PCMS coupler. The client adds its function
// u to the coupler and describes it to the server at Setup: its coordinate
// system, its geometry (here a uniform grid) and its space. The server
// builds a mirror of u from that description, without any code of its own
// for the client's grid, and transfers it.
//
// Each step the client sets u from a closed form that changes in time, sends
// it, and receives the server's result: u carried onto the server's mesh and
// projected back onto the client's grid. The client checks that the round
// trip keeps u close to the closed form. Run both with run.sh.

#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/coupler/coupler.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/scope_guard.hpp>

#include <Kokkos_Core.hpp>
#include <mpi.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>

namespace
{

using pcms::Real;

// the number of exchanges; the server runs as many
constexpr int NumSteps = 3;
constexpr Real TimeStep = 0.5;

// The round trip adds the error of the server's mesh and of the projection
// to the error of the grid itself, but keeps it within a small factor.
constexpr Real RoundTripFactor = 2.0;

// The coupler exchanges through ADIOS2 BP4 files, read as streams; a reader
// checks for the next step every 50 ms (the ADIOS2 default is 1 s).
const adios2::Params Transport{{"Streaming", "On"},
                               {"OpenTimeoutSecs", "60"},
                               {"BeginStepPollingFrequencySecs", "0.05"}};

// ## The closed form
//
// A functor with the time as a member, which AnalyticFunctor changes between
// steps.
struct Source
{
  Real t;
  KOKKOS_FUNCTION Real operator()(const pcms::AnalyticPoint& x) const
  {
    return Kokkos::cos(t) * Kokkos::sin(Kokkos::numbers::pi * x(0)) *
             Kokkos::sin(Kokkos::numbers::pi * x(1)) +
           Kokkos::sin(t) * x(0) * x(1);
  }
};

bool Run()
{
  // ## The client's space
  //
  // A coupled function's layout needs a name, which identifies its DOF
  // ordering to the coupler.
  const auto cartesian = pcms::csys::CreateCartesian(2);
  const auto space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(
      pcms::UniformGrid<2>{
        .edge_length = {1.0, 1.0}, .bot_left = {0.0, 0.0}, .divisions = {8, 8}},
      cartesian),
    1, 1, {.layout_name = "client_grid"});

  const auto closed_forms = pcms::CreateAnalyticSpace(cartesian);
  auto exact = closed_forms->CreateFunction("u", Source{0.0});
  const auto set_u = pcms::CreateInterpolator<Real>(closed_forms, space);
  const pcms::L2Integral error_of(space, closed_forms);

  // ## Connecting to the server
  //
  // The client's CouplerComm takes no partition; the server's decides it.
  // The application's name and transport must be the same on both sides.
  // AddFunction hands u to the coupler, which owns it from then on; the
  // handle reaches it, sends and receives it. Setup is collective over the
  // client and the server: here the client describes u.
  pcms::CouplerComm coupler("client", MPI_COMM_WORLD, false, {});
  auto* app = coupler.AddApplication("client_server", "",
                                     redev::TransportType::BP4, Transport);
  const auto u = app->AddFunction(space->CreateFunction<Real>("u"));
  app->Setup();

  // ## The exchange loop
  bool ok = true;
  std::printf("     t   error sent   error received\n");
  for (int step = 0; step < NumSteps; ++step) {
    const Real t = step * TimeStep;
    pcms::AnalyticFunctor<Source>(exact).t = t;
    set_u->Apply(exact, u.GetFunction());
    const Real sent = error_of.NormDifference(u.GetFunction(), exact);

    app->SendPhase([&] { u.Send(); });
    app->ReceivePhase([&] { u.Receive(); });

    const Real received = error_of.NormDifference(u.GetFunction(), exact);
    std::printf("  %.2f     %.2e         %.2e\n", t, sent, received);
    ok = ok && received < RoundTripFactor * sent;
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
  const pcms::ScopeGuard guard(argc, argv);
  try {
    if (!Run()) {
      std::fprintf(stderr,
                   "client FAILED: the round trip error is too large\n");
      return EXIT_FAILURE;
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "client error: %s\n", e.what());
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
