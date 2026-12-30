cmake_minimum_required(VERSION 3.24)
project(
  linkage
  LANGUAGES Fortran C
  VERSION 1.1.0
)
set(CMAKE_Fortran_STANDARD 2018)
set(CMAKE_Fortran_STANDARD_REQUIRED TRUE)

# Apply these before dependencies are added: numerical calculations require
# value-safe optimizations, and large temporary arrays can overflow the stack.
if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel|IntelLLVM")
  if(WIN32)
    add_compile_options(
      $<$<COMPILE_LANGUAGE:Fortran>:/heap-arrays>
      $<$<COMPILE_LANGUAGE:Fortran>:/fp:precise>
    )
  else()
    add_compile_options(
      $<$<COMPILE_LANGUAGE:Fortran>:-heap-arrays>
      "$<$<COMPILE_LANGUAGE:Fortran>:SHELL:-fp-model precise>"
    )
  endif()
endif()

# Find LINALG and autodiff, or build compatible versions.
include(FetchContent)
find_package(linalg 4.2.1 CONFIG QUIET)
if(NOT linalg_FOUND)
  FetchContent_Declare(
    linalg
    GIT_REPOSITORY "https://github.com/jchristopherson/linalg.git"
    GIT_TAG v4.2.1
  )
  FetchContent_MakeAvailable(linalg)
  if(NOT TARGET linalg::linalg)
    add_library(linalg::linalg ALIAS linalg)
  endif()
endif()

find_package(autodiff 1.1.0 CONFIG QUIET)
if(NOT autodiff_FOUND)
  FetchContent_Declare(
    autodiff
    GIT_REPOSITORY "https://github.com/jchristopherson/autodiff.git"
    GIT_TAG v1.1.0
  )
  FetchContent_MakeAvailable(autodiff)
endif()

find_package(diffeq 3.7.0 CONFIG QUIET)
if (NOT diffeq_FOUND)
  FetchContent_Declare(
    diffeq
    GIT_REPOSITORY "https://github.com/jchristopherson/diffeq.git"
    GIT_TAG v3.7.0
  )
  FetchContent_MakeAvailable(diffeq)
  if(NOT TARGET diffeq::diffeq)
    add_library(diffeq::diffeq ALIAS diffeq)
  endif()
endif()

find_package(nonlin 3.2.1 CONFIG QUIET)
if (NOT nonlin_FOUND)
  FetchContent_Declare(
    nonlin
    GIT_REPOSITORY "https://github.com/jchristopherson/nonlin.git"
    GIT_TAG v3.2.1
  )
  FetchContent_MakeAvailable(nonlin)
  if (NOT TARGET nonlin::nonlin)
    add_library(nonlin::nonlin ALIAS nonlin)
  endif()
endif()

# Confgiure everything
add_subdirectory(configure)

# Source
add_subdirectory(src)

# Installation Instructions
install(
  EXPORT ${PROJECT_NAME}-targets
  NAMESPACE ${PROJECT_NAME}::
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}"
)

# Testing
option(BUILD_TESTING "Build tests")
include(CTest)
message(STATUS "Build tests: ${BUILD_TESTING}")
if (${BUILD_TESTING})
  message(STATUS "Building LINKAGE tests.")
  enable_testing()
  add_subdirectory(test)
endif()

# Examples
option(BUILD_LINKAGE_EXAMPLES "Build LINKAGE examples.")
message(STATUS "Build LINKAGE examples: ${BUILD_LINKAGE_EXAMPLES}")
if (${BUILD_LINKAGE_EXAMPLES})
  add_subdirectory(examples)
endif()

# Benchmarks
option(BUILD_LINKAGE_BENCHMARKS "Build LINKAGE benchmarks.")
message(STATUS "Build LINKAGE benchmarks: ${BUILD_LINKAGE_BENCHMARKS}")
if (${BUILD_LINKAGE_BENCHMARKS})
  add_subdirectory(benchmarks)
endif()
