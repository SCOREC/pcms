#include "pcms/field/function_spaces.hpp"
#include "pcms/field/coordinate_map.hpp"
#include "pcms/utility/detail/common.hpp"
#include "pcms/geometry/geometry.hpp"
#include <memory>
#include <string>

namespace pcms
{

namespace
{

// The geometry of a space seen from the source system of a map.
class MappedGeometry final : public Geometry
{
public:
  MappedGeometry(std::shared_ptr<const Geometry> inner,
                 std::shared_ptr<const CoordinateMap> map)
    : inner_(std::move(inner)), map_(std::move(map))
  {
  }

  [[nodiscard]] const std::shared_ptr<const CoordinateSystem>&
  GetCoordinateSystem() const noexcept override
  {
    return map_->GetSourceCoordinateSystem();
  }

  [[nodiscard]] bool SupportsNearestBoundary() const noexcept override
  {
    return inner_->SupportsNearestBoundary();
  }

protected:
  // binds the images of the points on the inner geometry
  [[nodiscard]] std::shared_ptr<BoundPoints> BindImpl(
    const BindRequest& request) const override
  {
    const auto map = map_->Bind(request.query_coords);
    const auto [jacobian, inverse] = detail::Jacobians(*map);
    BindRequest inner{map->MappedPoints(), request.policy, {},
                      request.levels,      request.found,  request.previous};
    inner.levels.push_back({shared_from_this(), jacobian, inverse, {}});
    return Forward(*inner_, std::move(inner));
  }

private:
  std::shared_ptr<const Geometry> inner_;
  std::shared_ptr<const CoordinateMap> map_;
};

// A space whose evaluators are those of `inner` at the binds of a
// MappedGeometry.
class MappedSpace final : public FunctionSpace
{
public:
  MappedSpace(std::shared_ptr<const FunctionSpace> inner,
              std::shared_ptr<const MappedGeometry> geometry)
    : FunctionSpace(inner->GetLayout(), nullptr, std::move(geometry)),
      inner_(std::move(inner))
  {
  }

  [[nodiscard]] bool Supports(DifferentialOperator op) const noexcept override
  {
    return inner_->Supports(op);
  }

  [[nodiscard]] bool HasNodalDOFs() const noexcept override
  {
    return inner_->HasNodalDOFs();
  }

protected:
  [[nodiscard]] FieldDataVariant CreateFieldData(
    Type /*storage_type*/, ValueBasis /*basis*/) const override
  {
    throw pcms_error(NoFields());
  }

  void ValidateFieldData(const FieldDataVariant& /*data*/) const override
  {
    throw pcms_error(NoFields());
  }

private:
  static std::string NoFields()
  {
    return "CreateMappedSpace: a mapped space evaluates the fields of its "
           "inner space, which creates them";
  }

  PointEvaluatorVariant CreatePointEvaluatorImpl(
    Type value_type, std::shared_ptr<const BoundPoints> bound,
    DifferentialOperator op) const override
  {
    return detail::apply_to_type(
      value_type, [&](auto type) -> PointEvaluatorVariant {
        using T = typename decltype(type)::type;
        return inner_->CreatePointEvaluator<T>(bound, op);
      });
  }

  std::shared_ptr<const FunctionSpace> inner_;
};

} // namespace

std::shared_ptr<const FunctionSpace> CreateMappedSpace(
  std::shared_ptr<const FunctionSpace> space,
  std::shared_ptr<const CoordinateMap> to_source)
{
  if (space == nullptr || to_source == nullptr) {
    throw pcms_error("CreateMappedSpace: the space and the map must not be "
                     "null");
  }
  if (!detail::SameCoordinateSystem(to_source->GetTargetCoordinateSystem(),
                                    space->GetCoordinateSystem())) {
    throw pcms_error(
      "CreateMappedSpace: the map takes points to '" +
      std::string(to_source->GetTargetCoordinateSystem()->Kind()) +
      "', not to the space's coordinate system '" +
      std::string(space->GetCoordinateSystem()->Kind()) + "'");
  }
  auto geometry = std::make_shared<MappedGeometry>(space->GetGeometry(),
                                                   std::move(to_source));
  return std::make_shared<MappedSpace>(std::move(space), std::move(geometry));
}

} // namespace pcms
