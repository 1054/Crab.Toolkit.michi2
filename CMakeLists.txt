cmake_minimum_required(VERSION 3.16)
project(michi2 LANGUAGES C CXX)

# MiChi2: a generic multi-template fitting core.
# The Python package that drives it is described in docs/refactor/design.md.

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type (default Release)." FORCE)
endif()

option(MICHI2_BUILD_TESTS "Build the tests of the C++ core" ON)

enable_testing()
add_subdirectory(core)
