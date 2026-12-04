add_executable(distributed_interpolation distributed_interpolation.cpp)
target_link_libraries(distributed_interpolation PRIVATE pcms::field
                                                        pcms::transfer Omega_h::omega_h)
