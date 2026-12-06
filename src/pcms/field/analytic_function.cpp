#include "pcms/field/analytic_function.hpp"
#include "pcms/field/detail/point_evaluator_factory.hpp"
#include "pcms/field/layout/empty.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/types.hpp"
#include <cstdint>

namespace pcms::detail
{
namespace
{

// every point found; Reset has marked them
class AnalyticBound final : public BoundPoints
{
public:
  AnalyticBound(std::shared_ptr<const Geometry> geometry,
                const BindRequest& request)
    : BoundPoints(std::move(geometry), request)
  {
  }

  using BoundPoints::LocatedPointValues;

protected:
  void RebindImpl() override {}
};

// all of a coordinate system's space, without a search
class AnalyticGeometry final : public Geometry
{
public:
  explicit AnalyticGeometry(std::shared_ptr<const CoordinateSystem> system)
    : system_(std::move(system))
  {
  }

  [[nodiscard]] const std::shared_ptr<const CoordinateSystem>&
  GetCoordinateSystem() const noexcept override
  {
    return system_;
  }

protected:
  [[nodiscard]] Real DomainStart(int axis) const override
  {
    for (const auto& periodic : system_->PeriodicAxes()) {
      if (periodic.axis == axis) {
        return -periodic.length / 2;
      }
    }
    return 0;
  }

  [[nodiscard]] std::shared_ptr<BoundPoints> BindImpl(
    const BindRequest& request) const override
  {
    return std::make_shared<AnalyticBound>(shared_from_this(), request);
  }

private:
  std::shared_ptr<const CoordinateSystem> system_;
};

template <typename T>
class AnalyticEvaluator final : public PointEvaluator<T>
{
public:
  AnalyticEvaluator(std::shared_ptr<const AnalyticBound> bound,
                    std::shared_ptr<const FieldLayout> layout)
    : PointEvaluator<T>(std::move(bound), DifferentialOperator::Value,
                        std::move(layout))
  {
  }

protected:
  void EvaluateImpl(const Field<T>& field,
                    ValueView<T, DeviceMemorySpace> values) const override
  {
    const auto* data =
      dynamic_cast<const AnalyticDataBase<T>*>(&field.GetData());
    if (data == nullptr) {
      throw pcms_error("AnalyticSpace: the field is not an analytic function");
    }
    const auto& bound = static_cast<const AnalyticBound&>(this->Bound());
    data->Evaluate(MakeConstRank2View(bound.LocatedPointValues()),
                   MakeRank1View(bound.FoundPoints()), values.GetValues());
  }
};

template <typename T>
class AnalyticEvaluatorFactory final
  : public TypedPointEvaluatorFactory<T, AnalyticBound>
{
public:
  AnalyticEvaluatorFactory(std::shared_ptr<const Geometry> geometry,
                           std::shared_ptr<const FieldLayout> layout)
    : TypedPointEvaluatorFactory<T, AnalyticBound>(std::move(geometry)),
      layout_(std::move(layout))
  {
  }

protected:
  std::unique_ptr<PointEvaluator<T>> CreateEvaluator(
    std::shared_ptr<const AnalyticBound> bound,
    DifferentialOperator /*op*/) const override
  {
    return std::make_unique<AnalyticEvaluator<T>>(std::move(bound), layout_);
  }

private:
  std::shared_ptr<const FieldLayout> layout_;
};

} // namespace

template <typename T>
auto AnalyticSpaceBase<T>::CreateParts(
  std::shared_ptr<const CoordinateSystem> system, int num_components) -> Parts
{
  if (system == nullptr) {
    throw pcms_error(
      "CreateAnalyticSpace: the coordinate system must not be null");
  }
  if (num_components < 1) {
    throw pcms_error(
      "CreateAnalyticSpace: the number of components must be positive");
  }
  auto layout =
    std::make_shared<field::EmptyFieldLayout>(system, num_components);
  auto evaluator = std::make_shared<AnalyticEvaluatorFactory<T>>(
    std::make_shared<AnalyticGeometry>(std::move(system)), layout);
  return {std::move(layout), std::move(evaluator)};
}

template <typename T>
FieldDataVariant AnalyticSpaceBase<T>::CreateFieldData(
  Type /*storage_type*/, ValueBasis /*basis*/) const
{
  throw pcms_error("AnalyticSpace::CreateFunction: the space's functions are "
                   "created from their functors");
}

template <typename T>
void AnalyticSpaceBase<T>::ValidateFieldData(const FieldDataVariant& data) const
{
  const auto* typed = std::get_if<std::unique_ptr<FieldData<T>>>(&data);
  if (typed == nullptr ||
      dynamic_cast<const AnalyticDataBase<T>*>(typed->get()) == nullptr) {
    throw pcms_error("AnalyticSpace::CreateFunction: the data is not of an "
                     "analytic function of this value type");
  }
}

template class AnalyticSpaceBase<std::int32_t>;
template class AnalyticSpaceBase<std::int64_t>;
template class AnalyticSpaceBase<float>;
template class AnalyticSpaceBase<double>;

} // namespace pcms::detail
