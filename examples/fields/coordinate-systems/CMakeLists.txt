add_executable(coordinate_systems main.cpp)
target_link_libraries(coordinate_systems PRIVATE pcms::pcms)
add_test(NAME example_coordinate_systems COMMAND coordinate_systems)
