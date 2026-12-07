#include "pcms/field/analytic_function.hpp"
#include "pcms/field/layout/empty.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/detail/types.hpp"
#include <variant>

namespace pcms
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
      dynamic_cast<const detail::AnalyticDataBase<T>*>(&field.GetData());
    PCMS_ALWAYS_ASSERT(data != nullptr); // ValidateFieldData checked it
    const auto& bound = static_cast<const AnalyticBound&>(this->Bound());
    data->Evaluate(MakeConstRank2View(bound.LocatedPointValues()),
                   MakeRank1View(bound.FoundPoints()), values.GetValues());
  }
};

std::shared_ptr<const FieldLayout> CreateLayout(
  std::shared_ptr<const CoordinateSystem> system, int num_components)
{
  if (system == nullptr) {
    throw pcms_error(
      "CreateAnalyticSpace: the coordinate system must not be null");
  }
  if (num_components < 1) {
    throw pcms_error(
      "CreateAnalyticSpace: the number of components must be positive");
  }
  return std::make_shared<field::EmptyFieldLayout>(std::move(system),
                                                   num_components);
}

} // namespace

AnalyticSpace::AnalyticSpace(std::shared_ptr<const CoordinateSystem> system,
                             ValueBasis basis, int num_components)
  : FunctionSpace(CreateLayout(system, num_components), nullptr,
                  std::make_shared<AnalyticGeometry>(system)),
    basis_(detail::CreationBasis(system, num_components, std::move(basis)))
{
}

FieldDataVariant AnalyticSpace::CreateFieldData(Type /*storage_type*/,
                                                ValueBasis /*basis*/) const
{
  throw pcms_error("AnalyticSpace::CreateFunction: create analytic functions "
                   "from a functor");
}

void AnalyticSpace::ValidateFieldData(const FieldDataVariant& data) const
{
  std::visit(
    [this](const auto& typed) {
      using T =
        typename std::decay_t<decltype(typed)>::element_type::value_type;
      if (dynamic_cast<const detail::AnalyticDataBase<T>*>(typed.get()) ==
          nullptr) {
        throw pcms_error("AnalyticSpace::CreateFunction: the data is not of "
                         "an analytic function");
      }
      if (typed->GetValueBasis() != basis_) {
        throw pcms_error("AnalyticSpace::CreateFunction: the data's value "
                         "basis is not the space's");
      }
    },
    data);
}

PointEvaluatorVariant AnalyticSpace::CreatePointEvaluatorImpl(
  Type value_type, std::shared_ptr<const BoundPoints> bound,
  DifferentialOperator op) const
{
  PCMS_ALWAYS_ASSERT(op == DifferentialOperator::Value); // Supports gated it
  auto typed = std::dynamic_pointer_cast<const AnalyticBound>(std::move(bound));
  PCMS_ALWAYS_ASSERT(typed != nullptr); // the geometry check passed
  return detail::apply_to_type(
    value_type, [&](auto type) -> PointEvaluatorVariant {
      using T = typename decltype(type)::type;
      return std::make_unique<AnalyticEvaluator<T>>(typed, GetLayout());
    });
}

std::shared_ptr<const AnalyticSpace> CreateAnalyticSpace(
  std::shared_ptr<const CoordinateSystem> system, ValueBasis basis,
  int num_components)
{
  return std::make_shared<const AnalyticSpace>(
    std::move(system), std::move(basis), num_components);
}

} // namespace pcms
