cmake_minimum_required(VERSION 3.20)
project(mcalc VERSION 0.1.0 DESCRIPTION "Dense matrix, linear algebra and FFT core" LANGUAGES CXX)

option(MCALC_BUILD_TESTS "Build the tests" ${PROJECT_IS_TOP_LEVEL})
option(MCALC_BUILD_BENCH "Build the benchmark" ${PROJECT_IS_TOP_LEVEL})
option(MCALC_NATIVE "Optimise for this machine's CPU (-march=native); binaries may not run elsewhere" OFF)
option(MCALC_BUILD_APPS "Build the matcalc and curvefit programs" ${PROJECT_IS_TOP_LEVEL})
option(MCALC_SANITIZE "Build tests with AddressSanitizer + UBSan (GCC/Clang)" OFF)

if(PROJECT_IS_TOP_LEVEL AND NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# The library is header-only: other projects link mcalc::mcalc to get the include path and C++20.
add_library(mcalc INTERFACE)
add_library(mcalc::mcalc ALIAS mcalc)
target_include_directories(mcalc INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_compile_features(mcalc INTERFACE cxx_std_20)

# Warnings and options for this repo's own executables only.
add_library(mcalc_dev_options INTERFACE)
if(MSVC)
  target_compile_options(mcalc_dev_options INTERFACE /W4 /permissive- /utf-8)
else()
  target_compile_options(mcalc_dev_options INTERFACE -Wall -Wextra -Wpedantic -Wshadow)
  if(MCALC_NATIVE)
    target_compile_options(mcalc_dev_options INTERFACE -march=native)
  endif()
  if(MCALC_SANITIZE)
    target_compile_options(mcalc_dev_options INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(mcalc_dev_options INTERFACE -fsanitize=address,undefined)
  endif()
endif()

if(MCALC_BUILD_TESTS)
  enable_testing()
  add_executable(mcalc_tests
    tests/test_main.cpp tests/test_matrix.cpp tests/test_lu.cpp tests/test_qr.cpp
    tests/test_fft.cpp tests/test_io.cpp tests/test_sparse.cpp tests/test_eigen.cpp)
  target_link_libraries(mcalc_tests PRIVATE mcalc::mcalc mcalc_dev_options)
  add_test(NAME mcalc_tests COMMAND mcalc_tests)
endif()

if(MCALC_BUILD_BENCH)
  add_executable(mcalc_bench bench/bench.cpp)
  target_link_libraries(mcalc_bench PRIVATE mcalc::mcalc mcalc_dev_options)
endif()

if(MCALC_BUILD_APPS)
  add_subdirectory(apps)
endif()

# Install: headers + a CMake package, so other projects can use find_package(mcalc).
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
install(DIRECTORY include/mcalc DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(TARGETS mcalc EXPORT mcalcTargets)
install(EXPORT mcalcTargets NAMESPACE mcalc:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/mcalc)
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/mcalcConfig.cmake
  "include(\"\${CMAKE_CURRENT_LIST_DIR}/mcalcTargets.cmake\")\n")
write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/mcalcConfigVersion.cmake
  COMPATIBILITY SameMinorVersion ARCH_INDEPENDENT)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/mcalcConfig.cmake ${CMAKE_CURRENT_BINARY_DIR}/mcalcConfigVersion.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/mcalc)
