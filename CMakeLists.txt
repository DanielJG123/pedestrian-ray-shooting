cmake_minimum_required(VERSION 3.18)  # find_path(... REQUIRED) needs 3.18
project(pedestrian_ray_shooting VERSION 0.1.0 LANGUAGES CXX)

option(PRS_BUILD_TESTS "Build the tests" ON)
option(PRS_BUILD_TOOLS "Build the benchmark and example programs" ON)

find_path(GMP_INCLUDE_DIR NAMES gmpxx.h REQUIRED)
find_library(GMP_LIBRARY NAMES gmp REQUIRED)
find_library(GMPXX_LIBRARY NAMES gmpxx REQUIRED)

add_library(prs INTERFACE)
add_library(prs::prs ALIAS prs)
target_include_directories(prs INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>)
target_include_directories(prs SYSTEM INTERFACE ${GMP_INCLUDE_DIR})
target_link_libraries(prs INTERFACE ${GMPXX_LIBRARY} ${GMP_LIBRARY})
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

include(GNUInstallDirs)
install(DIRECTORY include/prs DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
