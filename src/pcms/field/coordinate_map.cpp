#include "pcms/field/coordinate_map.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/detail/value_transform.hpp"
#include "pcms/utility/coordinate_systems/cartesian.hpp"
#include "pcms/utility/coordinate_systems/cylindrical.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/profile.hpp"
#include <Kokkos_Core.hpp>
#include <string>
#include <type_traits>

namespace pcms
{

namespace
{

using ExecutionSpace = DeviceMemorySpace::execution_space;

// The kernels of the maps between coordinate systems: the image of a point
// and the Jacobian jacobian[3 * j + i] = d out_j / d x_i there. On the axis
// R = 0 the angle is the one atan2 gives and the Jacobian is written with
// R = 1 in its angular entries, the convention of a zero scale factor in
// ValueConversion: physical components then rotate by that angle.

// (x, y, z) -> (R, theta, Z), theta = atan2(y, x) in (-pi, pi]
struct CartesianToCylindricalKernel
{
  KOKKOS_FUNCTION void operator()(const Kokkos::Array<Real, 3>& x,
                                  Kokkos::Array<Real, 3>& out,
                                  Kokkos::Array<Real, 9>& jacobian) const
  {
    const Real r = Kokkos::sqrt(x[0] * x[0] + x[1] * x[1]);
    const Real theta = Kokkos::atan2(x[1], x[0]);
    const Real c = Kokkos::cos(theta);
    const Real s = Kokkos::sin(theta);
    const Real r_safe = r > 0 ? r : Real(1);
    out[0] = r;
    out[1] = theta;
    out[2] = x[2];
    jacobian = {c, s, 0, -s / r_safe, c / r_safe, 0, 0, 0, 1};
  }
};

// (R, theta, Z) -> (x, y, z)
struct CylindricalToCartesianKernel
{
  KOKKOS_FUNCTION void operator()(const Kokkos::Array<Real, 3>& x,
                                  Kokkos::Array<Real, 3>& out,
                                  Kokkos::Array<Real, 9>& jacobian) const
  {
    const Real c = Kokkos::cos(x[1]);
    const Real s = Kokkos::sin(x[1]);
    const Real r_safe = x[0] != 0 ? x[0] : Real(1);
    out[0] = x[0] * c;
    out[1] = x[0] * s;
    out[2] = x[2];
    jacobian = {c, -r_safe * s, 0, s, r_safe * c, 0, 0, 0, 1};
  }
};

// S coordinates -> S + 1, coordinate `axis` of the image fixed at `value`
template <int S>
struct InsertionKernel
{
  int axis;
  Real value;

  KOKKOS_FUNCTION void operator()(
    const Kokkos::Array<Real, S>& x, Kokkos::Array<Real, S + 1>& out,
    Kokkos::Array<Real, static_cast<std::size_t>(S + 1) * S>& jacobian) const
  {
    for (int j = 0, i = 0; j <= S; ++j) {
      out[j] = j == axis ? value : x[i];
      for (int k = 0; k < S; ++k) {
        jacobian[S * j + k] = j != axis && k == i ? 1 : 0;
      }
      i += j == axis ? 0 : 1;
    }
  }
};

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
    const auto evaluator =
      space.CreatePointEvaluator<Real>(bound, DifferentialOperator::Gradient);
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

BoundCoordinateMap::BoundCoordinateMap(
  std::shared_ptr<const CoordinateSystem> system,
  Kokkos::View<Real**, DeviceMemorySpace> mapped,
  Kokkos::View<Real***, DeviceMemorySpace> jacobian)
  : system_(std::move(system)),
    mapped_(std::move(mapped)),
    jacobian_(std::move(jacobian))
{
  if (jacobian_.extent(0) != mapped_.extent(0) ||
      jacobian_.extent(1) != mapped_.extent(1)) {
    throw pcms_error("BoundCoordinateMap: the Jacobian must be shaped "
                     "[points][target dimension][source dimension]");
  }
  if (jacobian_.extent(1) == jacobian_.extent(2)) {
    jacobian_inverse_ = detail::InvertMatrices(detail::Jacobian(*this));
  }
}

CoordinateView<DeviceMemorySpace> BoundCoordinateMap::MappedPoints() const
{
  return CoordinateView<DeviceMemorySpace>(system_,
                                           MakeConstRank2View(mapped_));
}

CoordinateMap::CoordinateMap(std::shared_ptr<const CoordinateSystem> source,
                             std::shared_ptr<const CoordinateSystem> target)
  : source_(std::move(source)), target_(std::move(target))
{
  if (source_ == nullptr || target_ == nullptr) {
    throw pcms_error("CoordinateMap: coordinate systems must not be null");
  }
}

std::unique_ptr<BoundCoordinateMap> CoordinateMap::Bind(
  const CoordinateView<DeviceMemorySpace>& query_points) const
{
  PCMS_FUNCTION_TIMER;
  auto self = weak_from_this().lock();
  if (self == nullptr) {
    throw pcms_error("CoordinateMap::Bind: coordinate maps must be owned by "
                     "std::shared_ptr");
  }
  if (!pcms::detail::SameCoordinateSystem(query_points.GetCoordinateSystem(),
                                          source_)) {
    throw pcms_error("CoordinateMap::Bind: points are tagged with coordinate "
                     "system '" +
                     std::string(query_points.GetCoordinateSystem()->Kind()) +
                     "' but this map's source coordinate system is '" +
                     std::string(source_->Kind()) + "'");
  }
  auto bound = BindImpl(query_points);
  // BindImpl kernels read the caller's point buffer, which the caller may
  // release as soon as Bind returns.
  ExecutionSpace().fence("CoordinateMap::Bind: complete binding");
  if (bound == nullptr ||
      bound->NumPoints() !=
        static_cast<LO>(query_points.GetValues().extent(0)) ||
      !pcms::detail::SameCoordinateSystem(
        bound->MappedPoints().GetCoordinateSystem(), target_)) {
    throw pcms_error("CoordinateMap::Bind: BindImpl must return one mapped "
                     "point per query point, in the target coordinate system");
  }
  bound->map_ = std::move(self);
  return bound;
}

std::shared_ptr<const CoordinateMap> CreateCartesianToCylindrical()
{
  return CreateCoordinateMap<3, 3>(csys::CreateCartesian(3),
                                   csys::CreateCylindricalRThetaZ(),
                                   CartesianToCylindricalKernel{});
}

std::shared_ptr<const CoordinateMap> CreateCylindricalToCartesian()
{
  return CreateCoordinateMap<3, 3>(csys::CreateCylindricalRThetaZ(),
                                   csys::CreateCartesian(3),
                                   CylindricalToCartesianKernel{});
}

std::shared_ptr<const CoordinateMap> CreateCoordinateEmbedding(
  std::shared_ptr<const CoordinateSystem> source,
  std::shared_ptr<const CoordinateSystem> target, int axis, Real value)
{
  if (source == nullptr || target == nullptr) {
    throw pcms_error(
      "CreateCoordinateEmbedding: coordinate systems must not be null");
  }
  const int dim = source->Dimension();
  if (target->Dimension() != dim + 1 || dim > 2 || axis < 0 || axis > dim) {
    throw pcms_error("CreateCoordinateEmbedding: the target must have one "
                     "coordinate more than the source (at most 3), and the "
                     "axis must be one of its coordinates");
  }
  if (dim == 1) {
    return CreateCoordinateMap<1, 2>(std::move(source), std::move(target),
                                     InsertionKernel<1>{axis, value});
  }
  return CreateCoordinateMap<2, 3>(std::move(source), std::move(target),
                                   InsertionKernel<2>{axis, value});
}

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
  if (!position->GetSpace().Supports(DifferentialOperator::Gradient)) {
    throw pcms_error("CreateCoordinateMap: the position's space does not "
                     "evaluate gradients");
  }
  return std::make_shared<const PositionMap>(std::move(position));
}

} // namespace pcms
