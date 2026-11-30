#ifndef PCMS_COUPLER_DESCRIPTION_HPP
#define PCMS_COUPLER_DESCRIPTION_HPP

// Private: the description of functions a client sends to the server in
// ApplicationComm::Setup.

#include "pcms/field/field.hpp"
#include "pcms/utility/types.hpp"
#include <map>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace pcms::detail
{

/// @brief The light description of functions and the heavy block of the
///        values of the functions their geometries hold
struct Description
{
  std::string text;
  std::vector<Real> values;
};

/// @brief Describes `functions`; a function whose space no kind describes is
///        described by its layout's name and sizes
/// @throws pcms_error if a function or its layout has no name
[[nodiscard]] Description Describe(
  std::span<const FunctionVariant* const> functions);

/// @brief Matches the described functions with the functions of `own` of the
///        same name, which must be the same: the same description or, for a
///        space no kind describes, the same layout name, basis and, with
///        `sizes`, holder and component counts
/// @return the name of each described function, in order, and whether `own`
///         lacks it
/// @throws pcms_error for an invalid description, a function that differs
///         (naming the first key path that does), or one `own` lacks whose
///         space no kind describes
[[nodiscard]] std::vector<std::pair<std::string, bool>> Match(
  std::string_view text, const std::map<std::string, FunctionVariant>& own,
  bool sizes);

/// @return the described functions, rebuilt, in order
/// @throws pcms_error for an unknown version, kind or key, a dangling
///         reference, a space no kind describes, or values that do not fit
[[nodiscard]] std::vector<FunctionVariant> Rebuild(
  const Description& description);

} // namespace pcms::detail

#endif // PCMS_COUPLER_DESCRIPTION_HPP
