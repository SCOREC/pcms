add_executable(mesh_fields main.cpp)
target_link_libraries(mesh_fields PRIVATE pcms::pcms Omega_h::omega_h)
add_example_test_on_ranks(example_mesh_fields mesh_fields)
