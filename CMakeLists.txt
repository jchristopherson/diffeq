# Master CMAKE Build Script
cmake_minimum_required(VERSION 3.24)
project(
    diffeq
    LANGUAGES Fortran C CXX
    VERSION 3.6.1
)
set(CMAKE_Fortran_STANDARD 2018)
set(CMAKE_Fortran_STANDARD_REQUIRED TRUE)

# Confgiure everything
add_subdirectory(configure)

# Source
add_subdirectory(src)

# Install
install(
    EXPORT ${PROJECT_NAME}-targets
    NAMESPACE ${PROJECT_NAME}::
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}"
)

# Testing
option(BUILD_TESTING "Build tests")
include(CTest)
message(STATUS "Build DIFFEQ tests: ${BUILD_TESTING}")
if (BUILD_TESTING)
    enable_testing()
    add_subdirectory(test)
endif()

# Examples
option(BUILD_DIFFEQ_EXAMPLES "Build DIFFEQ examples")
message(STATUS "Build DIFFEQ examples: ${BUILD_DIFFEQ_EXAMPLES}")
if (BUILD_DIFFEQ_EXAMPLES)
    add_subdirectory(examples)
endif()

option(BUILD_DIFFEQ_BENCHMARKS "Build DIFFEQ benchmarks" OFF)
if (BUILD_DIFFEQ_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()
