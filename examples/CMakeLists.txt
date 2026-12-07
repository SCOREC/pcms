# In-tree examples. external-usage-example and core-usage-example are
# standalone projects built against an installed pcms and are not added here.
if(PCMS_ENABLE_OMEGA_H)
  add_subdirectory(coordinate-transformation-example)
  add_subdirectory(distributed-interpolation-example)
endif()
