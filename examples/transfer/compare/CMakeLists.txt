add_executable(transfer_compare main.cpp)
target_link_libraries(transfer_compare PRIVATE pcms::pcms Omega_h::omega_h)
add_test(NAME example_transfer_compare COMMAND transfer_compare)
