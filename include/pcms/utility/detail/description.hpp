#ifndef PCMS_UTILITY_DETAIL_DESCRIPTION_HPP
#define PCMS_UTILITY_DETAIL_DESCRIPTION_HPP

#include <memory>
#include <string_view>

namespace pcms::detail
{

class DescriptionWriter; // pcms/field/detail/description.hpp
class DescriptionReader; // pcms/field/detail/description.hpp

/// @brief The name and version of a describable kind
struct DescriptionKind
{
  std::string_view name;
  int version = 1;
};

/// @brief Creates an object of a kind from its description
template <typename Base>
using KindCreator = std::shared_ptr<const Base> (*)(DescriptionReader&);

/// @brief Registers the creator of `kind` among the kinds of `Base`
///        (CoordinateSystem, Geometry or FunctionSpace)
template <typename Base>
void RegisterKind(DescriptionKind kind, KindCreator<Base> create);

/// @return the creator of `kind` among the kinds of `Base`, or null
template <typename Base>
[[nodiscard]] KindCreator<Base> FindKind(DescriptionKind kind);

/// @brief Reaches the protected description members of CoordinateSystem,
///        Geometry and FunctionSpace
struct DescriptionAccess
{
  template <typename T>
  [[nodiscard]] static DescriptionKind Kind(const T& object)
  {
    return object.DescribedKind();
  }

  template <typename T>
  static void Describe(const T& object, DescriptionWriter& writer)
  {
    object.Describe(writer);
  }
};

} // namespace pcms::detail

#endif // PCMS_UTILITY_DETAIL_DESCRIPTION_HPP
