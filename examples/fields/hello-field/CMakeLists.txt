add_executable(hello_field main.cpp)
target_link_libraries(hello_field PRIVATE pcms::pcms)
add_test(NAME example_hello_field COMMAND hello_field)
