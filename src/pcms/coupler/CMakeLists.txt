set(PCMS_COUPLER_HEADERS
        ../../../include/pcms/coupler/coupler_types.hpp
        ../../../include/pcms/coupler/detail/coupler_types.hpp
        ../../../include/pcms/coupler/detail/global_data_interface.hpp
        ../../../include/pcms/coupler/detail/field_communicator.hpp
        ../../../include/pcms/coupler/coupler.hpp
        ../../../include/pcms/coupler/detail/field_serializer.hpp
        ../../../include/pcms/coupler/detail/field_layout_communicator.hpp
        ../../../include/pcms/coupler/detail/field_exchange_planner.hpp
        partition.hpp
        description.hpp
        ../../../include/pcms/coupler/overlap_mask.hpp
        ../../../include/pcms/coupler/detail/global_communicator.hpp
)


set(PCMS_COUPLER_SOURCES
        coupler.cpp
        description.cpp
        field_layout_communicator.cpp
        field_exchange_planner.cpp
)

add_library(pcms_coupler ${PCMS_COUPLER_SOURCES})
set_target_properties(pcms_coupler PROPERTIES
        OUTPUT_NAME pcmscoupler
        EXPORT_NAME coupler)
# Only the public headers (include/pcms/...) are installed; the private
# headers next to the sources are private sources of the target.
set(PCMS_COUPLER_HEADERS_PUBLIC ${PCMS_COUPLER_HEADERS})
list(FILTER PCMS_COUPLER_HEADERS_PUBLIC INCLUDE REGEX "/include/pcms/")
set(PCMS_COUPLER_HEADERS_PRIVATE ${PCMS_COUPLER_HEADERS})
list(FILTER PCMS_COUPLER_HEADERS_PRIVATE EXCLUDE REGEX "/include/pcms/")
target_sources(pcms_coupler
  PUBLIC FILE_SET coupler TYPE HEADERS BASE_DIRS ${PROJECT_SOURCE_DIR}/include/pcms
         FILES ${PCMS_COUPLER_HEADERS_PUBLIC}
  PRIVATE ${PCMS_COUPLER_HEADERS_PRIVATE})
add_library(pcms::coupler ALIAS pcms_coupler)
target_compile_features(pcms_coupler PUBLIC cxx_std_20)

target_link_libraries(pcms_coupler PUBLIC
        redev::redev
        MPI::MPI_CXX
        Kokkos::kokkos
        pcms::utility
        pcms::field)

if(PCMS_ENABLE_OMEGA_H)
    target_link_libraries(pcms_coupler PRIVATE Omega_h::omega_h)
endif()

target_link_libraries(pcms_coupler
        PRIVATE $<BUILD_LOCAL_INTERFACE:nlohmann_json::nlohmann_json>)
# nvcc 12.1 cannot parse nlohmann-json's std::ranges specialization
target_compile_definitions(pcms_coupler PRIVATE JSON_HAS_RANGES=0)

if (PCMS_ENABLE_OMEGA_H_MESHFIELDS)
    target_link_libraries(pcms_coupler PRIVATE meshfields::meshfields)
endif ()

target_include_directories(pcms_coupler INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/../..>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

install(
        TARGETS pcms_coupler
        EXPORT pcms_coupler-targets
        INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/pcms/coupler
        FILE_SET coupler DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/pcms
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

install(
        EXPORT pcms_coupler-targets
        NAMESPACE pcms::
        DESTINATION ${PCMS_INSTALL_CMAKEDIR})
