# The PCMS examples: a project of its own that builds in-tree
# (PCMS_ENABLE_EXAMPLES) or against an installed PCMS:
#
#   cmake -S examples -B build-examples -Dpcms_DIR=<prefix>/lib/cmake/pcms
#   cmake --build build-examples && ctest --test-dir build-examples
#
# Every example is a test. Those that need a capability PCMS was built
# without are skipped. external-usage-example is a separate project.
cmake_minimum_required(VERSION 3.23)
project(pcms_examples LANGUAGES CXX)

if(PROJECT_IS_TOP_LEVEL)
  find_package(pcms REQUIRED)
  enable_testing()
endif()

# The example `target` as the tests <name>_1p and <name>_4p, each an MPI job
# of its own: mpiexec -n <ranks> [<preflags>] <target>
function(add_example_test_on_ranks name target)
  find_package(MPI REQUIRED)
  set(preflags "")
  if(MPIEXEC_PREFLAGS AND NOT MPIEXEC_PREFLAGS STREQUAL "none")
    set(preflags ${MPIEXEC_PREFLAGS})
  endif()
  foreach(ranks 1 4)
    if(ranks GREATER MPIEXEC_MAX_NUMPROCS)
      continue()
    endif()
    add_test(NAME ${name}_${ranks}p
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
                     ${preflags} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(${name}_${ranks}p PROPERTIES PROCESSORS ${ranks}
                         TIMEOUT 120 ENVIRONMENT OMP_NUM_THREADS=1)
  endforeach()
endfunction()

add_subdirectory(fields/hello-field)
add_subdirectory(fields/coordinate-systems)
add_subdirectory(transfer/vector-fields)
if(TARGET Omega_h::omega_h)
  add_subdirectory(fields/mesh-fields)
  add_subdirectory(transfer/compare)
  if(TARGET pcms::coupler)
    add_subdirectory(coupling/client-server)
    add_subdirectory(coupling/distributed)
  endif()
endif()
