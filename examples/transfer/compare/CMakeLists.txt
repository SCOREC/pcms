add_executable(transfer_compare main.cpp)
target_link_libraries(transfer_compare PRIVATE pcms::pcms Omega_h::omega_h)
add_example_test_on_ranks(example_transfer_compare transfer_compare)
