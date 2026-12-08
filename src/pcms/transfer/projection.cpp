#include "pcms/transfer/projection.hpp"
#include "pcms/transfer/constrained.hpp"
#include "pcms/transfer/galerkin_projection.hpp"
#include "pcms/utility/assert.hpp"

namespace pcms
{

std::unique_ptr<TransferOperator<Real>> CreateProjection(
  std::shared_ptr<const PointEvaluatorFactory> source,
  std::shared_ptr<const FunctionSpace> target_space, ProjectionOptions options)
{
  if (source == nullptr || target_space == nullptr) {
    throw pcms_error("CreateProjection: the source and the target space must "
                     "not be null");
  }
  return std::make_unique<transfer::GalerkinProjection>(
    std::move(source), std::move(target_space), options);
}

void Project(const Function<Real>& source, Function<Real>& target)
{
  Moments moments;
  if (!source.GetSpace().HasQuadrature()) {
    moments.source_integration = Gauss{};
  }
  CreateConstrained(
    CreateProjection(source.GetSpacePtr(), target.GetSpacePtr()), {moments})
    ->Apply(source, target);
}

} // namespace pcms
