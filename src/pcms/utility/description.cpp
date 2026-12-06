#include "pcms/utility/detail/description.hpp"
#include "pcms/utility/coordinate_system.hpp"
#include <map>
#include <string>
#include <utility>

namespace pcms
{
class Geometry;
class FunctionSpace;
} // namespace pcms

namespace pcms::detail
{

namespace
{

template <typename Base>
std::map<std::pair<std::string, int>, KindCreator<Base>>& Registry()
{
  static std::map<std::pair<std::string, int>, KindCreator<Base>> registry;
  return registry;
}

} // namespace

template <typename Base>
void RegisterKind(DescriptionKind kind, KindCreator<Base> create)
{
  Registry<Base>()[{std::string(kind.name), kind.version}] = create;
}

template <typename Base>
KindCreator<Base> FindKind(DescriptionKind kind)
{
  const auto& registry = Registry<Base>();
  const auto it = registry.find({std::string(kind.name), kind.version});
  return it == registry.end() ? nullptr : it->second;
}

template void RegisterKind<CoordinateSystem>(DescriptionKind,
                                             KindCreator<CoordinateSystem>);
template void RegisterKind<Geometry>(DescriptionKind, KindCreator<Geometry>);
template void RegisterKind<FunctionSpace>(DescriptionKind,
                                          KindCreator<FunctionSpace>);
template KindCreator<CoordinateSystem> FindKind<CoordinateSystem>(
  DescriptionKind);
template KindCreator<Geometry> FindKind<Geometry>(DescriptionKind);
template KindCreator<FunctionSpace> FindKind<FunctionSpace>(DescriptionKind);

} // namespace pcms::detail
