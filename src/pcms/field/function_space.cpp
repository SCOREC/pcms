#include "pcms/field/function_space.hpp"
#include "derivative_families.hpp"
#include "pcms/configuration.hpp"
#include "pcms/field/coordinate_map.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/common.hpp"
#include "pcms/field/detail/description.hpp"
#include "pcms/field/detail/simple_field_data.hpp"
#include <string>
#include <type_traits>

namespace pcms
{

detail::DescriptionKind FunctionSpace::DescribedKind() const
{
  throw pcms_error("Describe: the kind of the function space of layout '" +
                   layout_->GetName() + "' cannot be described");
}

void FunctionSpace::Describe(detail::DescriptionWriter& /*writer*/) const
{
  throw pcms_error("Describe: the kind of the function space of layout '" +
                   layout_->GetName() + "' cannot be described");
}

std::shared_ptr<const BoundPoints> FunctionSpace::BindDOFHolders() const
{
  auto map = geometry_->GetParameterMap();
  if (map == nullptr || layout_ == nullptr) {
    return nullptr;
  }
  auto holders = layout_->GetDOFHolderCoordinates();
  if (!detail::SameCoordinateSystem(holders.GetCoordinateSystem(),
                                    map->GetSourceCoordinateSystem())) {
    return nullptr;
  }
  return geometry_->Bind(std::move(holders));
}

CoordinateView<DeviceMemorySpace> FunctionSpace::GetDOFHolderCoordinates() const
{
  std::call_once(holders_once_, [this] { holders_ = BindDOFHolders(); });
  return holders_ != nullptr ? holders_->LocatedPoints()
                             : layout_->GetDOFHolderCoordinates();
}

FieldDataVariant FunctionSpace::CreateFieldData(Type storage_type,
                                                ValueBasis basis) const
{
  return detail::apply_to_type(storage_type, [&](auto tag) -> FieldDataVariant {
    using T = typename decltype(tag)::type;
    if constexpr (std::is_same_v<T, int8_t>) {
      throw pcms_error("FunctionSpace::CreateField: int8_t is not a supported "
                       "field type");
    } else {
      return std::make_unique<detail::SimpleFieldData<T>>(layout_,
                                                          std::move(basis));
    }
  });
}

void FunctionSpace::ValidateFieldData(const FieldDataVariant& data) const
{
  std::visit(
    [this](const auto& fd) {
      PCMS_ALWAYS_ASSERT(fd != nullptr);
      if (fd->GetDOFAccess() != nullptr &&
          fd->GetDOFAccess()->GetValues().size() !=
            detail::ExpectedFlatFieldDataSize(*layout_)) {
        throw pcms_error("FunctionSpace::CreateField: field data size does "
                         "not match layout");
      }
    },
    data);
}

const Quadrature& FunctionSpace::GetQuadrature() const
{
  if (!natural_) {
    throw pcms_error("FunctionSpace::GetQuadrature: this space has no "
                     "quadrature");
  }
  if (!quadrature_) {
    quadrature_ = natural_(geometry_);
  }
  return *quadrature_;
}

bool FunctionSpace::Supports(DifferentialOperator op) const noexcept
{
  return evaluator_ != nullptr ? evaluator_->Supports(op) ||
                                   detail::DerivesOperator(*evaluator_, op)
                               : op == DifferentialOperator::Value;
}

std::shared_ptr<const FunctionSpace> FunctionSpace::Owner() const
{
  if (weak_from_this().expired()) {
    throw pcms_error("FunctionSpace::CreateFunction: function spaces must be "
                     "owned by std::shared_ptr");
  }
  return shared_from_this();
}

PointEvaluatorVariant FunctionSpace::CreatePointEvaluatorImpl(
  Type value_type, std::shared_ptr<const BoundPoints> bound,
  DifferentialOperator op) const
{
  if (evaluator_ == nullptr) {
    throw pcms_error("CreatePointEvaluator: this function space does not "
                     "evaluate fields at points");
  }
  const bool derived = !evaluator_->Supports(op);
  return detail::apply_to_type(
    value_type, [&](auto type) -> PointEvaluatorVariant {
      using T = typename decltype(type)::type;
      if (!derived) {
        return evaluator_->CreatePointEvaluator<T>(std::move(bound), op);
      }
      if constexpr (std::is_same_v<T, Real>) {
        return detail::CreateDerivedEvaluator(evaluator_, std::move(bound), op);
      } else {
        throw pcms_error("CreatePointEvaluator: " + std::string(ToString(op)) +
                         " is derived for Real fields only");
      }
    });
}

FieldVariant FunctionSpace::CreateFieldImpl(Type storage_type,
                                            ValueBasis basis) const
{
  auto field_data = CreateFieldData(storage_type, std::move(basis));
  return std::visit(
    [this](auto&& fd) -> FieldVariant {
      using FD = std::decay_t<decltype(fd)>;
      using T = typename FD::element_type::value_type;
      return WrapField<T>(layout_, std::forward<decltype(fd)>(fd));
    },
    std::move(field_data));
}

FieldVariant FunctionSpace::CreateFieldImpl(FieldDataVariant data) const
{
  ValidateFieldData(data);
  return std::visit(
    [this](auto&& fd) -> FieldVariant {
      using FD = std::decay_t<decltype(fd)>;
      using T = typename FD::element_type::value_type;
      PCMS_ALWAYS_ASSERT(fd != nullptr);
      if constexpr (std::is_same_v<T, int8_t>) {
        throw pcms_error(
          "FunctionSpace::CreateField: int8_t is not a supported field type");
      } else {
        return WrapField<T>(layout_, std::forward<decltype(fd)>(fd));
      }
    },
    std::move(data));
}

} // namespace pcms

void pcms::detail::RegisterBuiltinKinds()
{
  static const bool registered = [] {
    RegisterSystemKinds();
    RegisterUniformGridKinds();
    RegisterEmbeddingKinds();
    RegisterLagrangeKinds();
    return true;
  }();
  (void)registered;
}
