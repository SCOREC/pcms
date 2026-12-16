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
#include <string>

namespace
{

using pcms::Real;

constexpr int NumSteps = 3;
constexpr Real TimeStep = 0.5;

constexpr Real RoundTripFactor = 2.0;

const adios2::Params Transport{{"Streaming", "On"},
                               {"OpenTimeoutSecs", "60"},
                               {"BeginStepPollingFrequencySecs", "0.05"}};

bool Check(bool passed, const std::string& what)
{
  if (!passed) {
    std::fprintf(stderr, "FAILED: %s\n", what.c_str());
  }
  return passed;
}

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
  const auto cartesian = pcms::csys::CreateCartesian(2);
  const auto space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(
      pcms::UniformGrid<2>{
        .edge_length = {1.0, 1.0}, .bot_left = {0.0, 0.0}, .divisions = {8, 8}},
      cartesian),
    1, 1, {.layout_name = "client_grid"});

  const auto closed_forms = pcms::CreateAnalyticSpace(cartesian);
  const auto set_u = pcms::CreateInterpolator<Real>(closed_forms, space);
  const pcms::L2Integral error_of(space, closed_forms);

  pcms::CouplerComm coupler("client", MPI_COMM_WORLD, false, {});
  auto* app = coupler.AddApplication("client_server", "",
                                     redev::TransportType::BP4, Transport);
  const auto u = app->AddFunction(space->CreateFunction<Real>("u"));
  app->Setup();

  std::printf("%5s %10s %14s\n", "t", "error sent", "error received");
  bool ok = true;
  for (int step = 0; step < NumSteps; ++step) {
    const Real t = step * TimeStep;
    const auto exact = closed_forms->CreateFunction("u", Source{t});
    set_u->Apply(exact, u.GetFunction());
    const Real sent = error_of.NormDifference(u.GetFunction(), exact);

    app->SendPhase([&] { u.Send(); });
    app->ReceivePhase([&] { u.Receive(); });

    const Real received = error_of.NormDifference(u.GetFunction(), exact);
    std::printf("%5.2f %10.2e %14.2e\n", t, sent, received);
    ok = Check(received < RoundTripFactor * sent,
               "t = " + std::to_string(t) + ": the round-trip error") &&
         ok;
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
  const pcms::ScopeGuard guard(argc, argv);
  try {
    return Run() ? EXIT_SUCCESS : EXIT_FAILURE;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return EXIT_FAILURE;
  }
}
