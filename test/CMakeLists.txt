# using ProcessorCount gets confused by the number of threads specified by
# OMP_NUM_THREADS. See https://cmake.org/cmake/help/latest/module/ProcessorCount.html
cmake_host_system_information(RESULT HOST_NPROC QUERY NUMBER_OF_LOGICAL_CORES)
message("TESTING ON SYSTEM WITH ${HOST_NPROC} CPU Cores")

# helper variables for readability
set(rendezvous 1)
set(notRendezvous 0)

# coupling tests need the coupler (redev/ADIOS2)
if(PCMS_ENABLE_OMEGA_H AND TARGET pcms::coupler)
  add_exe(test_ohClassPtn)
  set(cyclone1p ${PCMS_TEST_DATA_DIR}/cyclone/23elements/mesh.osh/)
  if(HOST_NPROC GREATER_EQUAL 3)
    dual_mpi_test(
      TESTNAME
      test_ohClassPtnSendRecv
      TIMEOUT
      4
      NAME1
      rdv
      EXE1
      test_ohClassPtn
      PROCS1
      2
      ARGS1
      ${rendezvous}
      ${cyclone1p}
      NAME2
      app
      EXE2
      test_ohClassPtn
      PROCS2
      1
      ARGS2
      ${notRendezvous}
      ${cyclone1p})
  endif()
  add_exe(test_distributed_layout)
  if(HOST_NPROC GREATER_EQUAL 2)
    mpi_test(test_distributed_layout_2p 2
             $<TARGET_FILE:test_distributed_layout>)
  endif()
  add_exe(test_distributed_field)
  target_link_libraries(test_distributed_field pcms::transfer)
  # not 3 ranks: Omega_h's build_box leaves a rank empty there, and fields on
  # an empty rank fail (Omega_h::Mesh::set_tag divides by the entity count)
  foreach(np 2 4)
    if(HOST_NPROC GREATER_EQUAL ${np})
      mpi_test(test_distributed_field_${np}p ${np}
               $<TARGET_FILE:test_distributed_field>)
    endif()
  endforeach()
  add_exe(test_distributed_coupling)
  add_exe(test_distributed_evaluate)
  target_link_libraries(test_distributed_evaluate pcms::transfer)
  add_exe(test_distributed_transfer)
  target_link_libraries(test_distributed_transfer pcms::transfer)
  # run by hand, not a test
  add_exe(bench_distributed_transfer)
  target_link_libraries(bench_distributed_transfer pcms::transfer)
  add_exe(test_distributed_evaluation)
  target_link_libraries(test_distributed_evaluation pcms::transfer)
  add_exe(test_distributed_forms)
  target_link_libraries(test_distributed_forms pcms::transfer)
  if(PCMS_ENABLE_OMEGA_H_MESHFIELDS)
    # distributed_test_utils.hpp includes the (private) MeshFields field data
    foreach(t test_distributed_layout test_distributed_field
              test_distributed_coupling test_distributed_evaluation
              test_distributed_forms test_distributed_evaluate
              test_distributed_transfer)
      target_link_libraries(${t} meshfields::meshfields)
    endforeach()
  endif()
  if(HOST_NPROC GREATER_EQUAL 2)
    mpi_test(test_distributed_coupling_2p 2
             $<TARGET_FILE:test_distributed_coupling>)
  endif()
  if(HOST_NPROC GREATER_EQUAL 2)
    mpi_test(test_distributed_evaluation_2p 2
             $<TARGET_FILE:test_distributed_evaluation>)
  endif()
  if(HOST_NPROC GREATER_EQUAL 4)
    mpi_test(test_distributed_evaluation_4p 4
             $<TARGET_FILE:test_distributed_evaluation>)
  endif()
  if(HOST_NPROC GREATER_EQUAL 2)
    mpi_test(test_distributed_forms_2p 2
             $<TARGET_FILE:test_distributed_forms>)
  endif()
  if(HOST_NPROC GREATER_EQUAL 4)
    mpi_test(test_distributed_forms_4p 4
             $<TARGET_FILE:test_distributed_forms>)
  endif()
  if(HOST_NPROC GREATER_EQUAL 2)
    mpi_test(test_distributed_evaluate_2p 2
             $<TARGET_FILE:test_distributed_evaluate>)
  endif()
  if(HOST_NPROC GREATER_EQUAL 4)
    mpi_test(test_distributed_evaluate_4p 4
             $<TARGET_FILE:test_distributed_evaluate>)
  endif()
  mpi_test(test_distributed_transfer_1p 1
           $<TARGET_FILE:test_distributed_transfer>)
  foreach(nprocs 2 3 4)
    if(HOST_NPROC GREATER_EQUAL ${nprocs})
      mpi_test(test_distributed_transfer_${nprocs}p ${nprocs}
               $<TARGET_FILE:test_distributed_transfer>)
    endif()
  endforeach()
  add_exe(test_ohClassPtn_appRibPtn)
  set(cyclone2p ${PCMS_TEST_DATA_DIR}/cyclone/23elements/2p.osh/)
  if(HOST_NPROC GREATER_EQUAL 4)
    dual_mpi_test(
      TESTNAME
      test_ohClassPtn_appRibPtn
      TIMEOUT
      8
      NAME1
      rdv
      EXE1
      test_ohClassPtn_appRibPtn
      PROCS1
      2
      ARGS1
      ${rendezvous}
      ${cyclone1p}
      NAME2
      app
      EXE2
      test_ohClassPtn_appRibPtn
      PROCS2
      2
      ARGS2
      ${notRendezvous}
      ${cyclone2p})
  endif()
  set(d3d1p ${PCMS_TEST_DATA_DIR}/d3d/d3d-full_9k_sfc.osh/)
  set(d3d1p_cpn ${PCMS_TEST_DATA_DIR}/d3d/1p.cpn)
  set(d3d2p_cpn ${PCMS_TEST_DATA_DIR}/d3d/2p.cpn)
  set(d3d4p_cpn ${PCMS_TEST_DATA_DIR}/d3d/4p.cpn)
  set(d3d8p_cpn ${PCMS_TEST_DATA_DIR}/d3d/8p.cpn)
  set(d3d16p_cpn ${PCMS_TEST_DATA_DIR}/d3d/16p.cpn)
  set(d3d16p ${PCMS_TEST_DATA_DIR}/d3d/d3d-full_9k_sfc_p16.osh/)
  add_exe(test_ohOverlap)
  if(HOST_NPROC GREATER_EQUAL 20)
    dual_mpi_test(
      TESTNAME
      test_ohOverlap_d3d_20p
      TIMEOUT
      20
      NAME1
      rdv
      EXE1
      test_ohOverlap
      PROCS1
      4
      ARGS1
      ${rendezvous}
      ${d3d1p}
      ${d3d4p_cpn}
      NAME2
      app
      EXE2
      test_ohOverlap
      PROCS2
      16
      ARGS2
      ${notRendezvous}
      ${d3d16p}
      ignored)
  endif()
  add_exe(test_GDI)
  tri_mpi_test(
          TESTNAME
          test_GDI
          TIMEOUT
          20
          NAME1
          app
          EXE1
          test_GDI
          PROCS1
          1
          ARGS1
          1
          NAME2
          rdv
          EXE2
          test_GDI
          PROCS2
          1
          ARGS2
          -1
          NAME3
          app
          EXE3
          test_GDI
          PROCS3
          1
          ARGS3
          0
  )

  set(d3d8p ${PCMS_TEST_DATA_DIR}/d3d/d3d-full_9k_sfc_p8.osh/)
  add_exe(test_twoClientOverlap)
  if(HOST_NPROC GREATER_EQUAL 28)
    tri_mpi_test(
      TESTNAME
      test_twoClientOverlap_d3d_28p
      TIMEOUT
      20
      NAME1
      rdv
      EXE1
      test_twoClientOverlap
      PROCS1
      4
      ARGS1
      -1
      ${d3d1p}
      ${d3d4p_cpn}
      NAME2
      client0
      EXE2
      test_twoClientOverlap
      PROCS2
      16
      ARGS2
      0
      ${d3d16p}
      ignored
      NAME3
      client1
      EXE3
      test_twoClientOverlap
      PROCS3
      8
      ARGS3
      1
      ${d3d8p}
      ignored)
  endif()
  add_executable(coupler_intersection test_coupler_intersection.cpp)
  target_link_libraries(coupler_intersection PUBLIC pcms::coupler pcms::transfer
                                                    test_support)
  if(HOST_NPROC GREATER_EQUAL 3)
    dual_mpi_test(
      TESTNAME
      test_coupler_intersection_server2
      TIMEOUT
      60
      NAME1
      server
      EXE1
      coupler_intersection
      PROCS1
      2
      ARGS1
      server
      ${PCMS_TEST_DATA_DIR}/123mesh/123.osh
      ${PCMS_TEST_DATA_DIR}/123mesh/123_2.cpn
      NAME2
      client
      EXE2
      coupler_intersection
      PROCS2
      1
      ARGS2
      client
      ${PCMS_TEST_DATA_DIR}/123mesh/123.osh
      ignored)
  endif()
  add_executable(field_communication test_field_communication.cpp)
  target_link_libraries(field_communication PUBLIC pcms::coupler test_support)
  if(HOST_NPROC GREATER_EQUAL 4)
    tri_mpi_test(
      TESTNAME
      test_field_communication_4p
      TIMEOUT
      40
      NAME1
      server
      EXE1
      field_communication
      PROCS1
      2
      ARGS1
      -1
      ${PCMS_TEST_DATA_DIR}/123mesh/123.osh
      ${PCMS_TEST_DATA_DIR}/123mesh/123_2.cpn
      NAME2
      client1
      EXE2
      field_communication
      PROCS2
      4
      ARGS2
      0
      ${PCMS_TEST_DATA_DIR}/123mesh/123_p4.osh
      ignored
      NAME3
      client2
      EXE3
      field_communication
      PROCS3
      4
      ARGS3
      1
      ${PCMS_TEST_DATA_DIR}/123mesh/123_p4.osh
      ignored)
  endif()
  add_executable(proxy_coupling test_proxy_coupling.cpp)
  target_link_libraries(proxy_coupling PUBLIC pcms::coupler test_support)
  if(HOST_NPROC GREATER_EQUAL 4)
    tri_mpi_test(
      TESTNAME
      test_proxy_coupling_4p
      TIMEOUT
      60
      NAME1
      rdv
      EXE1
      proxy_coupling
      PROCS1
      2
      ARGS1
      -1
      ${d3d1p}
      ${d3d2p_cpn}
      NAME2
      client0
      EXE2
      proxy_coupling
      PROCS2
      1
      ARGS2
      0
      ${d3d1p}
      ignored
      NAME3
      client1
      EXE3
      proxy_coupling
      PROCS3
      1
      ARGS3
      1
      ${d3d1p}
      ignored)
  endif()
  if(HOST_NPROC GREATER_EQUAL 26)
    tri_mpi_test(
      TESTNAME
      test_proxy_coupling_26p
      TIMEOUT
      20
      NAME1
      rdv
      EXE1
      proxy_coupling
      PROCS1
      2
      ARGS1
      -1
      ${d3d1p}
      ${d3d2p_cpn}
      NAME2
      client0
      EXE2
      proxy_coupling
      PROCS2
      16
      ARGS2
      0
      ${d3d16p}
      ignored
      NAME3
      client1
      EXE3
      proxy_coupling
      PROCS3
      8
      ARGS3
      1
      ${d3d8p}
      ignored)
  endif()
  if(HOST_NPROC GREATER_EQUAL 28)
    tri_mpi_test(
      TESTNAME
      test_proxy_coupling_28p
      TIMEOUT
      20
      NAME1
      rdv
      EXE1
      proxy_coupling
      PROCS1
      4
      ARGS1
      -1
      ${d3d1p}
      ${d3d4p_cpn}
      NAME2
      client0
      EXE2
      proxy_coupling
      PROCS2
      16
      ARGS2
      0
      ${d3d16p}
      ignored
      NAME3
      client1
      EXE3
      proxy_coupling
      PROCS3
      8
      ARGS3
      1
      ${d3d8p}
      ignored)
  endif()
  if(HOST_NPROC GREATER_EQUAL 32)
    tri_mpi_test(
      TESTNAME
      test_proxy_coupling_32p
      TIMEOUT
      20
      NAME1
      rdv
      EXE1
      proxy_coupling
      PROCS1
      8
      ARGS1
      -1
      ${d3d1p}
      ${d3d8p_cpn}
      NAME2
      client0
      EXE2
      proxy_coupling
      PROCS2
      16
      ARGS2
      0
      ${d3d16p}
      ignored
      NAME3
      client1
      EXE3
      proxy_coupling
      PROCS3
      8
      ARGS3
      1
      ${d3d8p}
      ignored)
  endif()
  if(HOST_NPROC GREATER_EQUAL 40)
    tri_mpi_test(
      TESTNAME
      test_proxy_coupling_40p
      TIMEOUT
      16
      NAME1
      rdv
      EXE1
      proxy_coupling
      PROCS1
      16
      ARGS1
      -1
      ${d3d1p}
      ${d3d16p_cpn}
      NAME2
      client0
      EXE2
      proxy_coupling
      PROCS2
      16
      ARGS2
      0
      ${d3d16p}
      ignored
      NAME3
      client1
      EXE3
      proxy_coupling
      PROCS3
      8
      ARGS3
      1
      ${d3d8p}
      ignored)
  endif()
endif()
# functions added by a client and matched or rebuilt by the server in Setup
if(TARGET pcms::coupler)
  add_exe(test_coupler_setup)
  target_link_libraries(test_coupler_setup pcms::transfer)
  foreach(engine BP4 SST)
    if(HOST_NPROC GREATER_EQUAL 2)
      dual_mpi_test(
        TESTNAME
        test_coupler_setup_1to1_${engine}
        TIMEOUT
        60
        NAME1
        server
        EXE1
        test_coupler_setup
        PROCS1
        1
        ARGS1
        server
        ${engine}
        1to1
        NAME2
        client
        EXE2
        test_coupler_setup
        PROCS2
        1
        ARGS2
        client
        ${engine}
        1to1)
    endif()
  endforeach()
  if(HOST_NPROC GREATER_EQUAL 3)
    dual_mpi_test(
      TESTNAME
      test_coupler_setup_server2_BP4
      TIMEOUT
      60
      NAME1
      server
      EXE1
      test_coupler_setup
      PROCS1
      2
      ARGS1
      server
      BP4
      server2
      NAME2
      client
      EXE2
      test_coupler_setup
      PROCS2
      1
      ARGS2
      client
      BP4
      server2)
  endif()
endif()
# the routing of distributed localization, without a mesh
add_executable(test_route_and_select test_route_and_select.cpp)
target_link_libraries(test_route_and_select pcms::localization MPI::MPI_CXX)
foreach(nprocs 1 2 3 4)
  if(HOST_NPROC GREATER_EQUAL ${nprocs})
    mpi_test(test_route_and_select_${nprocs}p ${nprocs}
             $<TARGET_FILE:test_route_and_select>)
  endif()
endforeach()
# unit tests
find_package(Catch2 3)
if(Catch2_FOUND)
  message(
    STATUS "Found Catch2: ${Catch2_DIR} (found version ${Catch2_VERSION})")
  # unit tests of the core (no Omega_h): splines and differential operators on
  # uniform grids, coordinate systems and maps, embedded and periodic
  # geometries and their spaces, and the projections with the matrix-free
  # solve
  set(PCMS_UNIT_TEST_SOURCES
      unit_test_main.cpp
      test_bounding_box.cpp
      test_shapes.cpp
      test_candidate_map.cpp
      test_error_handling.cpp
      test_spline_interpolator.cpp
      test_derivatives.cpp
      test_partial_derivatives.cpp
      test_uniform_grid_1d.cpp
      test_coordinate_transformation.cpp
      test_coordinate_metric.cpp
      test_embedding.cpp
      test_periodic_geometry.cpp
      test_uniform_grid_adjoint.cpp
      test_point_rows.cpp
      test_units.cpp
      test_value_array.cpp)
  if(PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION)
    list(APPEND PCMS_UNIT_TEST_SOURCES
         test_polynomial_reconstruction_mls_evaluation.cpp
         test_point_cloud_nd.cpp
         test_svd_serial.cpp
         test_mls_rows.cpp)
  endif()
  if(PCMS_ENABLE_XGC)
    list(APPEND PCMS_UNIT_TEST_SOURCES test_xgc_reverse_classification.cpp)
  endif()
  # unit tests that use the coupler
  if(TARGET pcms::coupler)
    list(APPEND PCMS_UNIT_TEST_SOURCES test_field_serializer.cpp
         test_coupler_description.cpp)
    if(PCMS_ENABLE_XGC)
      list(APPEND PCMS_UNIT_TEST_SOURCES test_xgc_field_data.cpp)
    endif()
    if(PCMS_ENABLE_OMEGA_H)
      list(APPEND PCMS_UNIT_TEST_SOURCES test_field_exchange_planner.cpp)
    endif()
    if(PCMS_ENABLE_MFEM)
      list(APPEND PCMS_UNIT_TEST_SOURCES test_mfem_adapter.cpp)
    endif()
  endif()

  if(PCMS_ENABLE_OMEGA_H)
    list(
      APPEND
      PCMS_UNIT_TEST_SOURCES
      test_embedded_acceptance.cpp
            test_eqdsk.cpp
      test_uniform_grid.cpp
      test_field_evaluation.cpp
      test_field_interpolation.cpp
      test_field_copy.cpp
      test_point_search.cpp
      test_uniform_grid_field.cpp
      test_mesh_geometry.cpp
      test_omega_h_field2_outofbounds.cpp
      test_omega_h_lagrange_field.cpp
      test_point_evaluator.cpp
      test_tagged_outputs.cpp
      test_bound_maps.cpp
      test_analytic_function.cpp
      test_bound_points.cpp
      test_query_points.cpp
      test_geometry.cpp)
  endif()

  if(PCMS_ENABLE_OMEGA_H AND PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION)
    list(APPEND PCMS_UNIT_TEST_SOURCES
      test_mls_basis.cpp
      test_rbf_interp.cpp
      test_normalisation.cpp
      test_interpolation_class.cpp
      test_polynomial_reconstruction_function_space.cpp)
  endif()

  if(PCMS_ENABLE_OMEGA_H)
    list(APPEND PCMS_UNIT_TEST_SOURCES
      test_omega_h_form_integrator_utils.cpp
      test_quadrature.cpp
      test_simplex_gauss_rules.cpp
      test_galerkin_projection.cpp
      test_field_metadata.cpp
      test_bilinear_form.cpp
      test_l2_inner_product.cpp
      test_fourier_space.cpp
      test_monte_carlo_projection.cpp
      test_preserved_functionals.cpp
      test_mesh_intersection_field_transfer.cpp
      test_mesh_intersection_prefilter.cpp
      test_omega_h_3d_conservative_projection.cpp
      test_omega_h_3d_analytic_mass.cpp
      test_omega_h_intersection_coverage.cpp
      test_omega_h_same_mesh_p0_to_p1.cpp)
  endif()
  
  add_executable(unit_tests ${PCMS_UNIT_TEST_SOURCES})
  
  if(PCMS_ENABLE_OMEGA_H_MESHFIELDS)
    target_link_libraries(unit_tests PUBLIC meshfields::meshfields)
  endif()

  if(PCMS_ENABLE_MFEM)
    target_link_libraries(unit_tests PUBLIC mfem)
  endif()

  target_link_libraries(unit_tests PUBLIC Catch2::Catch2 pcms::pcms
          pcms::transfer MPI::MPI_CXX)
  if(PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION)
    # test_svd_serial uses KokkosBatched directly
    target_link_libraries(unit_tests PUBLIC Kokkos::kokkoskernels)
  endif()
  if(PCMS_ENABLE_OMEGA_H)
    target_link_libraries(unit_tests PUBLIC Omega_h::omega_h)
  endif()
  target_include_directories(unit_tests PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

  if(PCMS_ENABLE_PETSC)
    target_link_libraries(unit_tests PRIVATE PETSc::PETSc)
  endif()

  if(PCMS_ENABLE_OMEGA_H AND PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION)
    add_executable(test_interpolation_on_ltx_mesh test_interpolation_on_ltx_mesh.cpp)
    target_link_libraries(test_interpolation_on_ltx_mesh PUBLIC Catch2::Catch2WithMain
                                                          pcms::pcms
                                                          pcms::transfer
                                                          Omega_h::omega_h)
    target_include_directories(test_interpolation_on_ltx_mesh PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
    add_test(NAME test_interpolation_on_ltx_mesh
            COMMAND test_interpolation_on_ltx_mesh
                    --degas2_mesh ${PCMS_TEST_DATA_DIR}/ltx-interpolation-case/ltx_graded_gauss.osh
                    --ltx_mesh ${PCMS_TEST_DATA_DIR}/ltx-interpolation-case/ltx
                    --data_root ${PCMS_TEST_DATA_DIR}/ltx-interpolation-case/
    )
  endif()

 include(Catch)
   Catch_discover_tests(unit_tests)
   add_executable(test_transient_timestepper test_transient_timestepper.cpp)
   target_link_libraries(test_transient_timestepper
           PRIVATE Catch2::Catch2WithMain pcms::transient)
   Catch_discover_tests(test_transient_timestepper)
else()
  message(WARNING "Catch2 not found. Disabling Unit Tests")
endif()

if(PCMS_ENABLE_MFEM AND TARGET pcms::coupler)
  add_executable(test_mfem_coupling test_mfem_coupling.cpp)
  target_link_libraries(test_mfem_coupling PUBLIC pcms::pcms mfem MPI::MPI_CXX)
  if(HOST_NPROC GREATER_EQUAL 2)
    dual_mpi_test(
      TESTNAME
      test_mfem_coupling
      TIMEOUT
      60
      NAME1
      server
      EXE1
      $<TARGET_FILE:test_mfem_coupling>
      PROCS1
      1
      ARGS1
      -1
      NAME2
      client
      EXE2
      $<TARGET_FILE:test_mfem_coupling>
      PROCS2
      1
      ARGS2
      0)
  endif()
endif()

if(PCMS_ENABLE_C)
  find_package(Kokkos REQUIRED)
  if(PCMS_ENABLE_XGC AND TARGET pcms::capi::core)
    add_executable(test_proxy_couple_xgc_c_interface
                   test_proxy_coupling_xgc_client.c)
    target_link_libraries(test_proxy_couple_xgc_c_interface
                          PUBLIC pcms::capi MPI::MPI_C Kokkos::kokkos)
    if(PCMS_ENABLE_OMEGA_H)
      add_executable(test_proxy_couple_xgc_cpp_interface
                     test_proxy_coupling_xgc_server.cpp)
      target_link_libraries(test_proxy_couple_xgc_cpp_interface
                            PUBLIC pcms::coupler MPI::MPI_C test_support)
      # New test with proper overlap mask feature (no hacky ownership modification)
      add_executable(test_proxy_couple_xgc_overlap_interface
                     test_proxy_coupling_xgc_server_overlap.cpp)
      target_link_libraries(test_proxy_couple_xgc_overlap_interface
                            PUBLIC pcms::coupler MPI::MPI_C test_support)
      if(HOST_NPROC GREATER_EQUAL 3)
        dual_mpi_test(
          TESTNAME
          xgc_proxy_to_xgc
          TIMEOUT
          30
          NAME1
          cinterface
          EXE1
          test_proxy_couple_xgc_c_interface
          PROCS1
          2
          ARGS1
          ${PCMS_TEST_DATA_DIR}/d3d/meshRclassification.txt
          NAME2
          cppinterface
          EXE2
          test_proxy_couple_xgc_cpp_interface
          PROCS2
          1
          ARGS2
          ${d3d1p}
          ${d3d1p_cpn}
          0)
        # Test with proper overlap mask feature (XGC adapter)
        dual_mpi_test(
          TESTNAME
          xgc_proxy_to_xgc_overlap
          TIMEOUT
          30
          NAME1
          cinterface
          EXE1
          test_proxy_couple_xgc_c_interface
          PROCS1
          2
          ARGS1
          ${PCMS_TEST_DATA_DIR}/d3d/meshRclassification.txt
          NAME2
          cppinterface_overlap
          EXE2
          test_proxy_couple_xgc_overlap_interface
          PROCS2
          1
          ARGS2
          ${d3d1p}
          ${d3d1p_cpn}
          0)
      endif()
      if(HOST_NPROC GREATER_EQUAL 6)
        dual_mpi_test(
          TESTNAME
          xgc_proxy_to_omega
          TIMEOUT
          30
          NAME1
          cinterface
          EXE1
          test_proxy_couple_xgc_c_interface
          PROCS1
          4
          ARGS1
          ${PCMS_TEST_DATA_DIR}/d3d/meshRclassification.txt
          NAME2
          cppinterface
          EXE2
          test_proxy_couple_xgc_cpp_interface
          PROCS2
          2
          ARGS2
          ${d3d1p}
          ${d3d2p_cpn}
          1)
        # Test with proper overlap mask feature (Omega-h adapter)
        dual_mpi_test(
          TESTNAME
          xgc_proxy_to_omega_overlap
          TIMEOUT
          30
          NAME1
          cinterface
          EXE1
          test_proxy_couple_xgc_c_interface
          PROCS1
          4
          ARGS1
          ${PCMS_TEST_DATA_DIR}/d3d/meshRclassification.txt
          NAME2
          cppinterface_overlap
          EXE2
          test_proxy_couple_xgc_overlap_interface
          PROCS2
          2
          ARGS2
          ${d3d1p}
          ${d3d2p_cpn}
          1)
      endif()
    endif()
  endif()
endif()
if(PCMS_ENABLE_FORTRAN)
  if(TARGET pcms::fortranapi::core)
    add_executable(test_proxy_coupling_xgc_client_fortran
                   test_proxy_coupling_xgc_client_fortran.f90)
    target_link_libraries(test_proxy_coupling_xgc_client_fortran
                          PUBLIC pcms::fortranapi MPI::MPI_Fortran)
    set_target_properties(test_proxy_coupling_xgc_client_fortran
                          PROPERTIES LINKER_LANGUAGE Fortran)
  endif()

  if(TARGET pcms::fortranapi::transfer)
    add_executable(test_interpolation_fortran_api
                   test_interpolation.f90)
    target_link_libraries(test_interpolation_fortran_api
                          PUBLIC pcms::fortranapi::transfer)
    set_target_properties(test_interpolation_fortran_api
                         PROPERTIES LINKER_LANGUAGE Fortran)
    add_test(
      NAME test_interpolation_fortran_api
      COMMAND
      $<TARGET_FILE:test_interpolation_fortran_api> ${PCMS_TEST_DATA_DIR}/cyclone/23elements/mesh.osh 23 19
    )
  endif()

  if(HOST_NPROC GREATER_EQUAL 4 AND TARGET pcms::fortranapi::core)
    dual_mpi_test(
      TESTNAME
      xgc_fortran_proxy_to_omega
      TIMEOUT
      30
      NAME1
      finterface
      EXE1
      test_proxy_coupling_xgc_client_fortran
      PROCS1
      2
      ARGS1
      ${PCMS_TEST_DATA_DIR}/d3d/meshRclassification.txt
      NAME2
      cppinterface
      EXE2
      test_proxy_couple_xgc_cpp_interface
      PROCS2
      2
      ARGS2
      ${d3d1p}
      ${d3d2p_cpn}
      1)
  endif()
endif()

if(TARGET test_support)
  add_executable(xgc_n0_server xgc_n0_coupling_server.cpp)
  target_link_libraries(xgc_n0_server PUBLIC pcms::transfer pcms::coupler test_support)
endif()

if(PCMS_VERIFY_PUBLIC_HEADERS)
  add_test(NAME public_headers_self_contained
           COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --config $<CONFIG>
                   --target all_verify_interface_header_sets --parallel)
endif()

# installed core headers must not include backend libraries
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME public_header_includes
           COMMAND ${Python3_EXECUTABLE}
                   ${PROJECT_SOURCE_DIR}/tools/check-public-includes.py
                   ${PROJECT_SOURCE_DIR})
endif()
