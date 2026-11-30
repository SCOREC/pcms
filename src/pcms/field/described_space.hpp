#ifndef PCMS_FIELD_DESCRIBED_SPACE_HPP
#define PCMS_FIELD_DESCRIBED_SPACE_HPP

// Private: a space that keeps the arguments it was created with.

#include "pcms/field/detail/description.hpp"
#include "pcms/field/function_space.hpp"
#include <memory>
#include <utility>

namespace pcms::detail
{

/// A space of kind `kind` that describes itself by `Fields(writer,
/// arguments)`, found by argument-dependent lookup
template <typename Arguments>
class DescribedSpace final : public FunctionSpace
{
public:
  template <typename... Space>
  DescribedSpace(DescriptionKind kind, Arguments arguments, Space&&... space)
    : FunctionSpace(std::forward<Space>(space)...),
      kind_(kind),
      arguments_(std::move(arguments))
  {
  }

protected:
  [[nodiscard]] DescriptionKind DescribedKind() const override { return kind_; }
  void Describe(DescriptionWriter& writer) const override
  {
    auto arguments = arguments_;
    Fields(writer, arguments);
  }

private:
  DescriptionKind kind_;
  Arguments arguments_;
};

} // namespace pcms::detail

#endif // PCMS_FIELD_DESCRIBED_SPACE_HPP
