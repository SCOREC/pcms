add_executable(vector_fields main.cpp)
target_link_libraries(vector_fields PRIVATE pcms::pcms)
add_test(NAME example_vector_fields COMMAND vector_fields)
