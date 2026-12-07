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

add_subdirectory(fields/hello-field)
add_subdirectory(fields/coordinate-systems)
add_subdirectory(transfer/vector-fields)
if(TARGET Omega_h::omega_h)
  add_subdirectory(fields/mesh-fields)
  add_subdirectory(transfer/compare)
  if(TARGET pcms::coupler)
    add_subdirectory(coupling/client-server)
  endif()
endif()

# In-tree only: uses PCMS's mpi_test.
if(TARGET Omega_h::omega_h AND COMMAND mpi_test)
  add_subdirectory(distributed-interpolation-example)
endif()
