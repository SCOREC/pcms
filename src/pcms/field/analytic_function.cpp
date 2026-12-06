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

// names the basis of the values; they live in the callable
template <typename T>
class AnalyticData final : public FieldData<T>
{
public:
  explicit AnalyticData(ValueBasis basis) : basis_(std::move(basis)) {}

  [[nodiscard]] FieldValueType GetValueType() const override
  {
    return FieldValueType::Scalar;
  }

  [[nodiscard]] const ValueBasis& GetValueBasis() const override
  {
    return basis_;
  }

private:
  ValueBasis basis_;
};

template <typename T>
class AnalyticEvaluator final : public PointEvaluator<T>
{
public:
  AnalyticEvaluator(std::shared_ptr<const AnalyticBound> bound,
                    std::shared_ptr<const FieldLayout> layout,
                    std::shared_ptr<const PointFunction<T>> fn)
    : PointEvaluator<T>(std::move(bound), DifferentialOperator::Value,
                        std::move(layout)),
      fn_(std::move(fn))
  {
  }

protected:
  void EvaluateImpl(const Field<T>& /*field*/,
                    ValueView<T, DeviceMemorySpace> values) const override
  {
    const auto& bound = static_cast<const AnalyticBound&>(this->Bound());
    fn_->Evaluate(MakeConstRank2View(bound.LocatedPointValues()),
                  MakeRank1View(bound.FoundPoints()), values.GetValues());
  }

private:
  std::shared_ptr<const PointFunction<T>> fn_;
};

template <typename T>
class AnalyticEvaluatorFactory final
  : public TypedPointEvaluatorFactory<T, AnalyticBound>
{
public:
  AnalyticEvaluatorFactory(std::shared_ptr<const Geometry> geometry,
                           std::shared_ptr<const FieldLayout> layout,
                           std::shared_ptr<const PointFunction<T>> fn)
    : TypedPointEvaluatorFactory<T, AnalyticBound>(std::move(geometry)),
      layout_(std::move(layout)),
      fn_(std::move(fn))
  {
  }

protected:
  std::unique_ptr<PointEvaluator<T>> CreateEvaluator(
    std::shared_ptr<const AnalyticBound> bound,
    DifferentialOperator /*op*/) const override
  {
    return std::make_unique<AnalyticEvaluator<T>>(std::move(bound), layout_,
                                                  fn_);
  }

private:
  std::shared_ptr<const FieldLayout> layout_;
  std::shared_ptr<const PointFunction<T>> fn_;
};

class AnalyticSpace final : public FunctionSpace
{
public:
  using FunctionSpace::FunctionSpace;

protected:
  [[nodiscard]] FieldDataVariant CreateFieldData(
    Type storage_type, ValueBasis basis) const override
  {
    return apply_to_type(storage_type, [&](auto tag) -> FieldDataVariant {
      using U = typename decltype(tag)::type;
      return std::make_unique<AnalyticData<U>>(std::move(basis));
    });
  }
};

} // namespace

template <typename T>
std::shared_ptr<const FunctionSpace> CreateAnalyticSpace(
  std::shared_ptr<const PointFunction<T>> fn,
  std::shared_ptr<const CoordinateSystem> system, int num_components)
{
  PCMS_ALWAYS_ASSERT(fn != nullptr);
  if (system == nullptr) {
    throw pcms_error(
      "CreateAnalyticFunction: the coordinate system must not be null");
  }
  if (num_components < 1) {
    throw pcms_error(
      "CreateAnalyticFunction: the number of components must be positive");
  }
  const auto layout =
    std::make_shared<field::EmptyFieldLayout>(system, num_components);
  const auto geometry = std::make_shared<AnalyticGeometry>(system);
  return std::make_shared<AnalyticSpace>(
    layout,
    std::make_shared<AnalyticEvaluatorFactory<T>>(geometry, layout,
                                                  std::move(fn)),
    geometry);
}

template std::shared_ptr<const FunctionSpace> CreateAnalyticSpace(
  std::shared_ptr<const PointFunction<std::int32_t>>,
  std::shared_ptr<const CoordinateSystem>, int);
template std::shared_ptr<const FunctionSpace> CreateAnalyticSpace(
  std::shared_ptr<const PointFunction<std::int64_t>>,
  std::shared_ptr<const CoordinateSystem>, int);
template std::shared_ptr<const FunctionSpace> CreateAnalyticSpace(
  std::shared_ptr<const PointFunction<float>>,
  std::shared_ptr<const CoordinateSystem>, int);
template std::shared_ptr<const FunctionSpace> CreateAnalyticSpace(
  std::shared_ptr<const PointFunction<double>>,
  std::shared_ptr<const CoordinateSystem>, int);

} // namespace pcms::detail
