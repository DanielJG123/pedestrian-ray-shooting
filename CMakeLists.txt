cmake_minimum_required(VERSION 3.18)
project(pedestrian_ray_shooting VERSION 0.1.1 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

option(PRS_BUILD_TESTS "Build the tests" ON)
option(PRS_BUILD_TOOLS "Build the benchmark and example programs" ON)

include(cmake/PRSFindGMP.cmake)
if(NOT TARGET prs::gmp)
    message(FATAL_ERROR "pedestrian-ray-shooting requires the GMP and GMPXX development files")
endif()

add_library(prs INTERFACE)
add_library(prs::prs ALIAS prs)
target_include_directories(prs INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_link_libraries(prs INTERFACE prs::gmp)
target_compile_features(prs INTERFACE cxx_std_17)

if(PRS_BUILD_TESTS)
    enable_testing()
    foreach(t test_polygon test_triangulation test_shortest_path test_steiner_triangulation
              test_walk test_point_location test_ray_shooter test_semantics test_invariance
              test_collinear test_stabbing test_visibility test_field_ray_shooter)
        add_executable(${t} tests/${t}.cpp)
        target_link_libraries(${t} PRIVATE prs::prs)
        if(NOT MSVC)
            target_compile_options(${t} PRIVATE -Wall -Wextra)
        endif()
        add_test(NAME ${t} COMMAND ${t})
    endforeach()
endif()

if(PRS_BUILD_TOOLS)
    add_executable(stabbing_benchmark tools/stabbing_benchmark.cpp)
    target_link_libraries(stabbing_benchmark PRIVATE prs::prs)
    add_executable(example_basic examples/basic.cpp)
    target_link_libraries(example_basic PRIVATE prs::prs)
endif()

set(prs_config_dir "${CMAKE_INSTALL_LIBDIR}/cmake/pedestrian_ray_shooting")
configure_package_config_file(cmake/pedestrian_ray_shootingConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/pedestrian_ray_shootingConfig.cmake"
    INSTALL_DESTINATION "${prs_config_dir}")
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/pedestrian_ray_shootingConfigVersion.cmake"
    COMPATIBILITY SameMinorVersion
    ARCH_INDEPENDENT)

install(DIRECTORY include/prs DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(TARGETS prs EXPORT PRSTargets)
install(EXPORT PRSTargets NAMESPACE prs:: DESTINATION "${prs_config_dir}")
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/pedestrian_ray_shootingConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/pedestrian_ray_shootingConfigVersion.cmake"
    cmake/PRSFindGMP.cmake
    DESTINATION "${prs_config_dir}")
install(FILES LICENSE DESTINATION "${CMAKE_INSTALL_DOCDIR}")

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
    set(CPACK_GENERATOR "TGZ")
    set(CPACK_PACKAGE_NAME "pedestrian-ray-shooting")
    set(CPACK_PACKAGE_FILE_NAME "${CPACK_PACKAGE_NAME}-${PROJECT_VERSION}")
    set(CPACK_RESOURCE_FILE_LICENSE "${CMAKE_CURRENT_SOURCE_DIR}/LICENSE")
    include(CPack)
endif()
if(PRS_BUILD_TESTS)
    add_test(NAME ci_intentional_failure COMMAND "${CMAKE_COMMAND}" -E false)
endif()
