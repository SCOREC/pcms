find_package(MPI REQUIRED)
add_executable(client_server_client client.cpp)
target_link_libraries(client_server_client PRIVATE pcms::pcms MPI::MPI_CXX)
add_executable(client_server_server server.cpp)
target_link_libraries(client_server_server PRIVATE pcms::pcms Omega_h::omega_h
                                                   MPI::MPI_CXX)

# run.sh starts the server and the client as two MPI jobs, in a directory of
# their own for the coupler's ADIOS2 files.
set(preflags "")
if(MPIEXEC_PREFLAGS AND NOT MPIEXEC_PREFLAGS STREQUAL "none")
  set(preflags ${MPIEXEC_PREFLAGS})
endif()
set(run_dir ${CMAKE_CURRENT_BINARY_DIR}/run)
file(MAKE_DIRECTORY ${run_dir})
add_test(
  NAME example_client_server
  COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/run.sh
          $<TARGET_FILE:client_server_server>
          $<TARGET_FILE:client_server_client> ${MPIEXEC_EXECUTABLE} ${preflags}
  WORKING_DIRECTORY ${run_dir})
set_tests_properties(example_client_server PROPERTIES PROCESSORS 2 TIMEOUT 120)
