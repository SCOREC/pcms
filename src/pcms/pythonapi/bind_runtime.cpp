#include "pcms/utility/scope_guard.hpp"
#include <optional>

namespace pcms
{

namespace
{
std::optional<ScopeGuard> g_py_runtimes;
} // namespace

// The runtimes of a ScopeGuard, started only where they are not already
// running (e.g. started by an embedding application or another module such as
// PyOmega_h); finalize() tears down only what this module started.
void initialize()
{
  g_py_runtimes.emplace();
}

void finalize()
{
  g_py_runtimes.reset();
}

} // namespace pcms
