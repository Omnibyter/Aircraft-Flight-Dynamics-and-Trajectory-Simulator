cmake_minimum_required(VERSION 3.16)
project(FlightDynamicsSim CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
if(MSVC)
  add_compile_options(/W4)
else()
  add_compile_options(-Wall -Wextra -Wpedantic)
endif()

add_library(fdsim
  src/atmosphere.cpp src/transforms.cpp src/aircraft.cpp src/dynamics.cpp
  src/trim.cpp src/simulator.cpp src/output.cpp)
target_include_directories(fdsim PUBLIC src)

add_executable(flightsim src/main.cpp)
target_link_libraries(flightsim PRIVATE fdsim)

enable_testing()
add_executable(vv_tests tests/vv_tests.cpp)
target_link_libraries(vv_tests PRIVATE fdsim)
target_compile_definitions(vv_tests PRIVATE DATA_DIR="${CMAKE_SOURCE_DIR}/data")
add_test(NAME vv_tests COMMAND vv_tests)
