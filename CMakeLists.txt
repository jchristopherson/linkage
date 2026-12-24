cmake_minimum_required(VERSION 3.24)
project(
  linkage
  LANGUAGES Fortran C
  VERSION 1.0.0
)
set(CMAKE_Fortran_STANDARD 2018)
set(CMAKE_Fortran_STANDARD_REQUIRED TRUE)

# Intel Fortran places automatic and temporary arrays on the stack, where those
# of a large model overflow the limit (1 MB by default on Windows). Set this
# before the dependencies are added, as they work on arrays of the same size.
if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel|IntelLLVM")
  if(WIN32)
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:/heap-arrays>)
  else()
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-heap-arrays>)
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

find_package(autodiff 1.1 CONFIG QUIET)
if(NOT autodiff_FOUND)
  FetchContent_Declare(
    autodiff
    GIT_REPOSITORY "https://github.com/jchristopherson/autodiff.git"
    GIT_TAG main
  )
  FetchContent_MakeAvailable(autodiff)
endif()

find_package(diffeq 3.7.0 CONFIG QUIET)
if (NOT diffeq_FOUND)
  FetchContent_Declare(
    diffeq
    GIT_REPOSITORY "https://github.com/jchristopherson/diffeq"
    # DIFFEQ PR 39: prescribed-motion derivatives for GGL.
    GIT_TAG 634fc83a0345713fd050e69c0df60f7da74b7029
  )
  FetchContent_MakeAvailable(diffeq)
  if(NOT TARGET diffeq::diffeq)
    add_library(diffeq::diffeq ALIAS diffeq)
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
