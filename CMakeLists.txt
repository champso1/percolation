cmake_minimum_required(VERSION 3.28)
project(percolation LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED YES)
set(CMAKE_EXPORT_COMPILE_COMMANDS YES)

add_subdirectory(vendor)

add_library(perc STATIC)
target_sources(perc PUBLIC ${CMAKE_SOURCE_DIR}/src/Percolation.cpp)
target_sources(perc PUBLIC
  FILE_SET cxx_module_files
  TYPE CXX_MODULES
  FILES ${CMAKE_SOURCE_DIR}/inc/percolation/Percolation.cppm)
find_package(GSL REQUIRED)
target_link_libraries(perc PUBLIC
  GSL::gsl GSL::gslcblas
  raylib)

foreach(X animate simulate calc_pc find_s)
  add_executable(${X} ${CMAKE_SOURCE_DIR}/src/${X}.cpp)
  target_include_directories(${X} PUBLIC ${CMAKE_SOURCE_DIR}/inc)
  target_link_libraries(${X} PRIVATE perc stdc++exp)
endforeach()

set(plot_scripts
  ${CMAKE_SOURCE_DIR}/res/rk.gplt
  ${CMAKE_SOURCE_DIR}/res/probs.gplt
  ${CMAKE_SOURCE_DIR}/res/pc.gplt
  ${CMAKE_SOURCE_DIR}/res/fit.gplt
  ${CMAKE_SOURCE_DIR}/res/gamma.gplt)
file(COPY ${plot_scripts} DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/plot-scripts)
