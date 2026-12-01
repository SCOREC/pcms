#include "pcms/utility/scope_guard.hpp"
#include "pcms/configuration.hpp"
#include "pcms/utility/assert.hpp"
#include <Kokkos_Core.hpp>
#include <mpi.h>
#include <string>
#ifdef PCMS_ENABLE_PETSC
#include <petscsys.h>
#endif

namespace pcms
{

ScopeGuard::ScopeGuard(std::optional<int> mpi_thread_level)
  : ScopeGuard(nullptr, nullptr, mpi_thread_level)
{
}

ScopeGuard::ScopeGuard(int& argc, char**& argv,
                       std::optional<int> mpi_thread_level)
  : ScopeGuard(&argc, &argv, mpi_thread_level)
{
}

ScopeGuard::ScopeGuard(int* argc, char*** argv,
                       std::optional<int> mpi_thread_level)
{
  try {
    int running = 0;
    MPI_Initialized(&running);
    if (running == 0) {
      const int required = mpi_thread_level.value_or(MPI_THREAD_FUNNELED);
      int provided = 0;
      if (MPI_Init_thread(argc, argv, required, &provided) != MPI_SUCCESS) {
        throw pcms_error("ScopeGuard: MPI_Init_thread failed");
      }
      mpi_ = true;
      if (provided < required) {
        throw pcms_error("ScopeGuard: MPI provides thread level " +
                         std::to_string(provided) + ", below the required " +
                         std::to_string(required));
      }
    }
    if (!Kokkos::is_initialized()) {
      if (argc != nullptr) {
        Kokkos::initialize(*argc, *argv);
      } else {
        Kokkos::initialize();
      }
      kokkos_ = true;
    }
#ifdef PCMS_ENABLE_PETSC
    PetscBool petsc_running = PETSC_FALSE;
    PetscInitialized(&petsc_running);
    if (!petsc_running) {
      if (PetscInitialize(argc, argv, nullptr, nullptr) != PETSC_SUCCESS) {
        throw pcms_error("ScopeGuard: PetscInitialize failed");
      }
      petsc_ = true;
    }
#endif
  } catch (...) {
    Finalize();
    throw;
  }
}

ScopeGuard::~ScopeGuard()
{
  Finalize();
}

void ScopeGuard::Finalize() noexcept
{
#ifdef PCMS_ENABLE_PETSC
  PetscBool petsc_finalized = PETSC_FALSE;
  PetscFinalized(&petsc_finalized);
  if (petsc_ && !petsc_finalized) {
    PetscFinalize();
  }
#endif
  if (kokkos_ && !Kokkos::is_finalized()) {
    Kokkos::finalize();
  }
  int mpi_finalized = 0;
  MPI_Finalized(&mpi_finalized);
  if (mpi_ && mpi_finalized == 0) {
    MPI_Finalize();
  }
}

} // namespace pcms
