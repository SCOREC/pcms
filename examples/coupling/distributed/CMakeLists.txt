find_package(MPI REQUIRED)
add_executable(coupling_distributed_client client.cpp)
target_link_libraries(coupling_distributed_client PRIVATE pcms::pcms
                                                          Omega_h::omega_h)
add_executable(coupling_distributed_server server.cpp)
target_link_libraries(coupling_distributed_server PRIVATE pcms::pcms
                                                          Omega_h::omega_h)

# run.sh starts the server on 4 ranks and the client on 2 as two MPI jobs, in
# a directory of their own for the coupler's ADIOS2 files.
set(preflags "")
if(MPIEXEC_PREFLAGS AND NOT MPIEXEC_PREFLAGS STREQUAL "none")
  set(preflags ${MPIEXEC_PREFLAGS})
endif()
set(run_dir ${CMAKE_CURRENT_BINARY_DIR}/run)
file(MAKE_DIRECTORY ${run_dir})
add_test(
  NAME example_coupling_distributed
  COMMAND
    sh ${CMAKE_CURRENT_SOURCE_DIR}/run.sh
    $<TARGET_FILE:coupling_distributed_server>
    $<TARGET_FILE:coupling_distributed_client> ${MPIEXEC_EXECUTABLE}
    ${MPIEXEC_NUMPROC_FLAG} ${preflags}
  WORKING_DIRECTORY ${run_dir})
set_tests_properties(
  example_coupling_distributed PROPERTIES PROCESSORS 6 TIMEOUT 120
                                          ENVIRONMENT OMP_NUM_THREADS=1)
