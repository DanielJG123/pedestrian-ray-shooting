cmake_minimum_required(VERSION 3.18)
project(prs_package_consumer LANGUAGES CXX)

find_package(pedestrian_ray_shooting 0.1 CONFIG REQUIRED)

add_executable(prs_package_smoke main.cpp)
target_link_libraries(prs_package_smoke PRIVATE prs::prs)

enable_testing()
add_test(NAME prs_package_smoke COMMAND prs_package_smoke)
