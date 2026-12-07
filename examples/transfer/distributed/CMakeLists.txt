find_package(MPI REQUIRED)
add_executable(transfer_distributed main.cpp)
target_link_libraries(transfer_distributed PRIVATE pcms::pcms Omega_h::omega_h)

# Runs on 1 and on 4 ranks, as an MPI job of its own:
# mpiexec -n <ranks> [<preflags>] transfer_distributed
set(preflags "")
if(MPIEXEC_PREFLAGS AND NOT MPIEXEC_PREFLAGS STREQUAL "none")
  set(preflags ${MPIEXEC_PREFLAGS})
endif()
foreach(ranks 1 4)
  if(ranks GREATER MPIEXEC_MAX_NUMPROCS)
    continue()
  endif()
  set(name example_transfer_distributed_${ranks}p)
  add_test(NAME ${name}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
                   ${preflags} $<TARGET_FILE:transfer_distributed>
                   ${MPIEXEC_POSTFLAGS})
  set_tests_properties(${name} PROPERTIES PROCESSORS ${ranks} TIMEOUT 120
                                          ENVIRONMENT OMP_NUM_THREADS=1)
endforeach()
