// The server of proxy_client: rebuilds the BOUT++ space of P from the
// client's description, interpolates P onto a 2x refined space and projects
// it back, three times.
#include <pcms/bout/detail/refine.hpp>
#include <pcms/coupler/coupler.hpp>
#include <pcms/transfer/constrained.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/utility/scope_guard.hpp>
#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <vector>

namespace
{

using pcms::Real;

constexpr int Steps = 3;

void Run(MPI_Comm comm)
{
  std::vector<int> ranks{0};
  std::vector<Real> cuts{0.0};
  pcms::CouplerComm coupler("bout_server", comm, true,
                            redev::Partition{redev::RCBPtn{2, ranks, cuts}});
  auto* app = coupler.AddApplication("elm_pb");
  app->Setup();

  const auto p = app->GetFunctionHandle<Real>("P");
  const auto coarse = p.GetSpacePtr();
  const auto fine = pcms::bout::detail::Refine(coarse, 2);
  auto p_fine =
    fine->CreateFunction<Real>("P", p.GetFunction().GetData().GetValueBasis());
  const auto interpolate = pcms::CreateInterpolator<Real>(coarse, fine);
  const auto coarsen = pcms::CreateConstrained(
    pcms::CreateProjection(fine, coarse), {pcms::Moments{}});
  for (int step = 0; step < Steps; ++step) {
    app->ReceivePhase([&] { p.Receive(); });
    interpolate->Apply(p.GetFunction(), p_fine);
    coarsen->Apply(p_fine, p.GetFunction());
    app->SendPhase([&] { p.Send(); });
  }
}

} // namespace

int main(int argc, char** argv)
{
  const pcms::ScopeGuard guard(argc, argv);
  try {
    Run(MPI_COMM_WORLD);
    return EXIT_SUCCESS;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "server: %s\n", e.what());
    return EXIT_FAILURE;
  }
}
