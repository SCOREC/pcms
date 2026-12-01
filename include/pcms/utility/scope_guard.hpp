#ifndef PCMS_UTILITY_SCOPE_GUARD_HPP
#define PCMS_UTILITY_SCOPE_GUARD_HPP

#include <optional>

namespace pcms
{

/// @brief The runtimes PCMS uses while in scope: MPI, Kokkos, then PETSc when
///        PCMS is built with it. Initializes those not running yet, in that
///        order, and finalizes them in reverse.
///
/// A program that initializes MPI itself must destroy the guard before its
/// own MPI_Finalize.
///
///   pcms::ScopeGuard guard(argc, argv);
class ScopeGuard
{
public:
  /// @param mpi_thread_level the MPI_THREAD_* level MPI_Init_thread requires;
  ///        MPI_THREAD_FUNNELED if none
  /// @throws pcms_error if MPI provides less than the required level
  explicit ScopeGuard(std::optional<int> mpi_thread_level = std::nullopt);
  /// @param argc, argv the command line; MPI, Kokkos and PETSc read their
  ///        options from it
  ScopeGuard(int& argc, char**& argv,
             std::optional<int> mpi_thread_level = std::nullopt);
  ScopeGuard(const ScopeGuard&) = delete;
  ScopeGuard& operator=(const ScopeGuard&) = delete;
  ScopeGuard(ScopeGuard&&) = delete;
  ScopeGuard& operator=(ScopeGuard&&) = delete;
  ~ScopeGuard();

private:
  ScopeGuard(int* argc, char*** argv, std::optional<int> mpi_thread_level);
  void Finalize() noexcept;

  bool mpi_ = false;
  bool kokkos_ = false;
  bool petsc_ = false;
};

} // namespace pcms

#endif // PCMS_UTILITY_SCOPE_GUARD_HPP
