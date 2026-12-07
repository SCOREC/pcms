#include "pcms/field/coordinate_map.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/utility/assert.hpp"
#include <Kokkos_Core.hpp>
#include <type_traits>

namespace pcms
{

namespace
{

// whether the evaluator's rank-2 output and the Jacobian a bound map stores
// are both row-major
constexpr bool RowMajor =
  std::is_same_v<detail::default_layout_for_memory_space_t<DeviceMemorySpace>,
                 Kokkos::layout_right> &&
  std::is_same_v<Kokkos::View<Real***, DeviceMemorySpace>::array_layout,
                 Kokkos::LayoutRight>;

// jacobian(p, t, j) = gradient(p, t * dp + j)
void Reshape(Kokkos::View<const Real**, DeviceMemorySpace> gradient,
             Kokkos::View<Real***, DeviceMemorySpace> jacobian)
{
  const int dp = static_cast<int>(jacobian.extent(2));
  Kokkos::parallel_for(
    "position_jacobian",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<3>>(
      {0, 0, 0}, {jacobian.extent(0), jacobian.extent(1), jacobian.extent(2)}),
    KOKKOS_LAMBDA(const std::size_t p, const std::size_t t,
                  const std::size_t j) {
      jacobian(p, t, j) = gradient(p, t * dp + j);
    });
}

// The coordinate map of a position: parameter system -> the position's
// coordinate system.
class PositionMap final : public CoordinateMap
{
public:
  explicit PositionMap(std::shared_ptr<const Function<Real>> position)
    : CoordinateMap(position->GetSpace().GetCoordinateSystem(),
                    position->GetData().GetValueBasis().system),
      position_(std::move(position))
  {
  }

protected:
  // the position and its Jacobian at the parameter points; points outside
  // the parameter geometry use its nearest cell
  [[nodiscard]] std::unique_ptr<BoundCoordinateMap> BindImpl(
    const CoordinateView<DeviceMemorySpace>& query_points) const override
  {
    const FunctionSpace& space = position_->GetSpace();
    const auto n = static_cast<LO>(query_points.GetValues().extent(0));
    const auto& parameter = GetSourceCoordinateSystem();
    const int dp = parameter->Dimension();
    const int dt = GetTargetCoordinateSystem()->Dimension();
    const auto bound = space.GetGeometry()->Bind(
      query_points, OutOfBoundsPolicy{OutOfBoundsMode::NEAREST_BOUNDARY});
    Kokkos::View<Real**, DeviceMemorySpace> mapped(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, "position_mapped"), n,
      dt);
    space.CreatePointEvaluator<Real>(bound)->Evaluate(
      *position_,
      ValueView<Real, DeviceMemorySpace>(position_->GetData().GetValueBasis(),
                                         MakeRank2View(mapped)));
    // block t of the gradient holds d x_t / d xi_j at column t * dp + j
    Kokkos::View<Real***, DeviceMemorySpace> jacobian(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, "position_jacobian"), n,
      dt, dp);
    const auto columns = static_cast<std::size_t>(dt) * dp;
    const auto evaluator = space.CreatePointEvaluator<Real>(
      bound, DifferentialOperator::CovariantDerivative);
    const ValueBasis covector{.system = parameter,
                              .scaling = ComponentScaling::Natural,
                              .variance = values::Covector};
    if constexpr (RowMajor) {
      // row-major (p, t * dp + j) is J(p, t, j): written in place
      evaluator->EvaluateInBasis(*position_,
                                 ValueView<Real, DeviceMemorySpace>(
                                   covector, Rank2View<Real, DeviceMemorySpace>(
                                               jacobian.data(), n, columns)));
    } else {
      Kokkos::View<Real**, DeviceMemorySpace> gradient("position_gradient", n,
                                                       columns);
      evaluator->EvaluateInBasis(
        *position_,
        ValueView<Real, DeviceMemorySpace>(covector, MakeRank2View(gradient)));
      Reshape(gradient, jacobian);
    }
    return std::make_unique<BoundCoordinateMap>(
      GetTargetCoordinateSystem(), std::move(mapped), std::move(jacobian));
  }

private:
  std::shared_ptr<const Function<Real>> position_;
};

} // namespace

std::shared_ptr<const CoordinateMap> CreateCoordinateMap(
  std::shared_ptr<const Function<Real>> position)
{
  if (position == nullptr) {
    throw pcms_error("CreateCoordinateMap: the position must not be null");
  }
  if (position->GetData().GetValueBasis().kind != ValueKind::Coordinates) {
    throw pcms_error("CreateCoordinateMap: the position's values must be "
                     "coordinates (ValueBasis::Coordinates)");
  }
  if (!position->GetSpace().Supports(
        DifferentialOperator::CovariantDerivative)) {
    throw pcms_error("CreateCoordinateMap: the position's space does not "
                     "evaluate gradients");
  }
  return std::make_shared<const PositionMap>(std::move(position));
}

} // namespace pcms
