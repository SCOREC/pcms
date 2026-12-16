#include <pcms/backends/omega_h/omega_h.hpp>
#include <pcms/coupler/coupler.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/scope_guard.hpp>

#include <Kokkos_Core.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <mpi.h>

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>

namespace
{

using pcms::Real;

constexpr int NumSteps = 3;
constexpr Real TimeStep = 0.5;

constexpr int ClientDivisions = 16;

constexpr Real RoundTripFactor = 2.0;
constexpr Real MomentTolerance = 1e-12;
constexpr Real RoundOff = 1e-13;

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

std::string Format(Real value)
{
  if (value < RoundOff) {
    return "< 1e-13";
  }
  char text[16];
  std::snprintf(text, sizeof(text), "%.2e", value);
  return text;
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

bool Run(Omega_h::Library& library)
{
  const auto world = library.world();
  const bool root = world->rank() == 0;

  auto mesh = Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0,
                                 ClientDivisions, ClientDivisions, 0);
  const auto cartesian = pcms::csys::CreateCartesian(2);
  const auto space = pcms::CreateLagrangeSpace(
    pcms::omega_h::CreateGeometry(mesh, cartesian), 1, 1,
    {.backend = pcms::LagrangeBackend::OmegaH, .layout_name = "client_mesh"});

  const auto closed_forms = pcms::CreateAnalyticSpace(cartesian);
  const auto set_u = pcms::CreateInterpolator<Real>(closed_forms, space);
  const pcms::L2Integral error_of(space, closed_forms);
  const pcms::L2Integral integral(space);
  auto sent = space->CreateFunction<Real>("sent");

  pcms::CouplerComm coupler("client", world->get_impl(), false, {});
  auto* app = coupler.AddApplication("coupling_distributed", "",
                                     redev::TransportType::BP4, Transport);
  const auto u = app->AddFunction(space->CreateFunction<Real>("u"));
  app->Setup();

  if (root) {
    std::printf("ranks: %d\n\n", world->size());
    std::printf("%5s %15s %10s %14s %12s\n", "t", "integral sent", "error sent",
                "error received", "moment error");
  }
  bool ok = true;
  for (int step = 0; step < NumSteps; ++step) {
    const Real t = step * TimeStep;
    const auto exact = closed_forms->CreateFunction("u", Source{t});
    set_u->Apply(exact, sent);
    set_u->Apply(exact, u.GetFunction());
    const Real sent_error = error_of.NormDifference(sent, exact);
    const Real sent_integral = integral.Apply(sent);

    app->SendPhase([&] { u.Send(); });
    app->ReceivePhase([&] { u.Receive(); });

    const Real received_error = error_of.NormDifference(u.GetFunction(), exact);
    const Real moment_error = pcms::MomentError(sent, u.GetFunction());
    if (root) {
      std::printf("%5.2f %15.12f %10.2e %14.2e %12s\n", t, sent_integral,
                  sent_error, received_error, Format(moment_error).c_str());
      const std::string at = "t = " + std::to_string(t);
      ok = Check(received_error < RoundTripFactor * sent_error,
                 at + ": the round-trip error") &&
           ok;
      ok =
        Check(moment_error < MomentTolerance, at + ": the moment error") && ok;
    }
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
  const pcms::ScopeGuard guard(argc, argv);
  try {
    Omega_h::Library library;
    return Run(library) ? EXIT_SUCCESS : EXIT_FAILURE;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return EXIT_FAILURE;
  }
}
