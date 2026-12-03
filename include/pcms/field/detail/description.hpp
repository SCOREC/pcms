#ifndef PCMS_FIELD_DETAIL_DESCRIPTION_HPP
#define PCMS_FIELD_DETAIL_DESCRIPTION_HPP

#include "pcms/field/field.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/detail/description.hpp"
#include "pcms/utility/types.hpp"
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace pcms::detail
{

/// @brief Writes the creation arguments of an object, key by key; a null
///        reference writes nothing
class DescriptionWriter
{
public:
  virtual ~DescriptionWriter() = default;

  virtual void operator()(std::string_view key, int value) = 0;
  virtual void operator()(std::string_view key, Real value) = 0;
  virtual void operator()(std::string_view key, bool value) = 0;
  virtual void operator()(std::string_view key, const std::string& value) = 0;
  virtual void operator()(std::string_view key,
                          const std::vector<int>& value) = 0;
  virtual void operator()(std::string_view key,
                          const std::vector<Real>& value) = 0;
  virtual void operator()(std::string_view key,
                          const std::vector<PeriodicAxis>& value) = 0;
  virtual void operator()(std::string_view key, const ValueBasis& value) = 0;
  virtual void operator()(
    std::string_view key,
    const std::shared_ptr<const CoordinateSystem>& value) = 0;
  virtual void operator()(std::string_view key,
                          const std::shared_ptr<const Geometry>& value) = 0;
  virtual void operator()(
    std::string_view key,
    const std::shared_ptr<const FunctionSpace>& value) = 0;
  virtual void operator()(
    std::string_view key,
    const std::shared_ptr<const Function<Real>>& value) = 0;
};

/// @brief Reads the creation arguments of an object, key by key; an absent
///        reference reads as null
class DescriptionReader
{
public:
  virtual ~DescriptionReader() = default;

  virtual void operator()(std::string_view key, int& value) = 0;
  virtual void operator()(std::string_view key, Real& value) = 0;
  virtual void operator()(std::string_view key, bool& value) = 0;
  virtual void operator()(std::string_view key, std::string& value) = 0;
  virtual void operator()(std::string_view key, std::vector<int>& value) = 0;
  virtual void operator()(std::string_view key, std::vector<Real>& value) = 0;
  virtual void operator()(std::string_view key,
                          std::vector<PeriodicAxis>& value) = 0;
  virtual void operator()(std::string_view key, ValueBasis& value) = 0;
  virtual void operator()(std::string_view key,
                          std::shared_ptr<const CoordinateSystem>& value) = 0;
  virtual void operator()(std::string_view key,
                          std::shared_ptr<const Geometry>& value) = 0;
  virtual void operator()(std::string_view key,
                          std::shared_ptr<const FunctionSpace>& value) = 0;
  virtual void operator()(std::string_view key,
                          std::shared_ptr<const Function<Real>>& value) = 0;
};

/// @brief Registers the kinds of PCMS, once
void RegisterBuiltinKinds();

// the kinds of each file
void RegisterSystemKinds();
void RegisterUniformGridKinds();
void RegisterEmbeddingKinds();
void RegisterLagrangeKinds();

} // namespace pcms::detail

#endif // PCMS_FIELD_DETAIL_DESCRIPTION_HPP
