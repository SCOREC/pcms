add_executable(mesh_fields main.cpp)
target_link_libraries(mesh_fields PRIVATE pcms::pcms Omega_h::omega_h)
add_test(NAME example_mesh_fields COMMAND mesh_fields)
