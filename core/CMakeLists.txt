# The core: a static library, the command-line program michi2-core, and its tests.

# ---------------------------------------------------------------- third party
# cminpack (Levenberg-Marquardt, as used by michi2 v05) and exprtk (constraint
# expressions). See CopyrightMINPACK.txt and readme.txt next to them.
add_library(cminpack STATIC
    third_party/cminpack/dpmpar_.c third_party/cminpack/enorm_.c third_party/cminpack/fdjac2_.c
    third_party/cminpack/lmdif1_.c third_party/cminpack/lmdif_.c third_party/cminpack/lmpar_.c
    third_party/cminpack/qrfac_.c third_party/cminpack/qrsolv_.c)
target_include_directories(cminpack PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/third_party/cminpack)
set_target_properties(cminpack PROPERTIES POSITION_INDEPENDENT_CODE ON)
if(NOT MSVC)
    target_compile_options(cminpack PRIVATE -w) # old-style C; not our code to clean up
endif()

# ---------------------------------------------------------------- optional formats
# CFITSIO and HDF5, to read and write libraries in the FITS and the HDF5
# format. Built without either, the core reads the ASCII format only and says
# so when it is given a file of the other; the tests of that format are
# skipped. Both are looked for with pkg-config, which the packages of them
# install everywhere, and in the usual places.
option(MICHI2_WITH_FITS "Read and write libraries in the FITS format (needs CFITSIO)" ON)
option(MICHI2_WITH_HDF5 "Read and write libraries in the HDF5 format (needs HDF5)" ON)
find_package(PkgConfig QUIET)
set(MICHI2_HAVE_FITS 0)
set(MICHI2_HAVE_HDF5 0)
if(MICHI2_WITH_FITS)
    if(PkgConfig_FOUND)
        pkg_check_modules(CFITSIO QUIET cfitsio)
    endif()
    find_path(CFITSIO_INCLUDE_DIR fitsio.h HINTS ${CFITSIO_INCLUDE_DIRS})
    find_library(CFITSIO_LIBRARY NAMES ${CFITSIO_LIBRARIES} cfitsio HINTS ${CFITSIO_LIBRARY_DIRS})
    if(CFITSIO_INCLUDE_DIR AND CFITSIO_LIBRARY)
        set(MICHI2_HAVE_FITS 1)
    else()
        message(STATUS "michi2: CFITSIO not found -- libraries in the FITS format are neither read nor written")
    endif()
endif()
if(MICHI2_WITH_HDF5)
    if(PkgConfig_FOUND)
        pkg_check_modules(HDF5 QUIET hdf5)
    endif()
    find_path(HDF5_INCLUDE_DIR hdf5.h HINTS ${HDF5_INCLUDE_DIRS})
    find_library(HDF5_LIBRARY NAMES ${HDF5_LIBRARIES} hdf5 HINTS ${HDF5_LIBRARY_DIRS})
    if(HDF5_INCLUDE_DIR AND HDF5_LIBRARY)
        set(MICHI2_HAVE_HDF5 1)
    else()
        message(STATUS "michi2: HDF5 not found -- libraries in the HDF5 format are neither read nor written")
    endif()
endif()
mark_as_advanced(CFITSIO_INCLUDE_DIR CFITSIO_LIBRARY HDF5_INCLUDE_DIR HDF5_LIBRARY)

# ---------------------------------------------------------------- the library
add_library(michi2_core STATIC
    src/library.cpp src/library_fits.cpp src/library_hdf5.cpp
    src/channels.cpp src/linear.cpp src/constraint.cpp src/legacy.cpp src/search.cpp src/model.cpp src/enumerate.cpp src/diagnostics.cpp src/mcmc.cpp src/nested.cpp src/gaussian.cpp)
target_include_directories(michi2_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include ${CMAKE_CURRENT_SOURCE_DIR}/third_party/exprtk)
target_link_libraries(michi2_core PUBLIC cminpack)
find_package(Threads REQUIRED)
target_link_libraries(michi2_core PUBLIC Threads::Threads)
target_compile_definitions(michi2_core PUBLIC MICHI2_HAVE_FITS=${MICHI2_HAVE_FITS} MICHI2_HAVE_HDF5=${MICHI2_HAVE_HDF5})
if(MICHI2_HAVE_FITS)
    target_include_directories(michi2_core PRIVATE ${CFITSIO_INCLUDE_DIR})
    target_link_libraries(michi2_core PUBLIC ${CFITSIO_LIBRARY})
endif()
if(MICHI2_HAVE_HDF5)
    target_include_directories(michi2_core PRIVATE ${HDF5_INCLUDE_DIR})
    target_link_libraries(michi2_core PUBLIC ${HDF5_LIBRARY})
endif()
if(NOT MSVC)
    target_compile_options(michi2_core PRIVATE -Wall -Wextra)
endif()
# No fused multiply-add: whether a*b + c is contracted depends on the processor
# (the arm64 compilers contract by default, the x86-64 ones have nothing to
# contract into), and a fit is to give the same numbers everywhere.
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(cminpack PRIVATE -ffp-contract=off)
endif()
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(michi2_core PRIVATE -ffp-contract=off)
endif()

# ---------------------------------------------------------------- the program
add_executable(michi2-core apps/michi2_core.cpp apps/run.cpp)
target_link_libraries(michi2-core PRIVATE michi2_core)
# nlohmann/json, for the run specification and the files of a run: the program's alone
target_include_directories(michi2-core PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/third_party)
set_target_properties(michi2-core PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")
install(TARGETS michi2-core RUNTIME DESTINATION bin)

# ---------------------------------------------------------------- the tests
if(MICHI2_BUILD_TESTS)
    foreach(test IN ITEMS test_library test_fits test_hdf5 test_channels test_linear test_limits test_constraint test_search test_turns test_model test_random test_enumerate test_diagnostics test_mcmc test_nested test_gaussian test_marginal test_progress)
        add_executable(${test} tests/${test}.cpp)
        target_link_libraries(${test} PRIVATE michi2_core)
        if(MICHI2_HAVE_FITS)
            target_include_directories(${test} PRIVATE ${CFITSIO_INCLUDE_DIR})
        endif()
        if(MICHI2_HAVE_HDF5)
            target_include_directories(${test} PRIVATE ${HDF5_INCLUDE_DIR})
        endif()
        if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
            target_compile_options(${test} PRIVATE -ffp-contract=off)
        endif()
        add_test(NAME ${test} COMMAND ${test})
        # a test prints SKIPPED when its format is not in this build
        set_tests_properties(${test} PROPERTIES SKIP_REGULAR_EXPRESSION "SKIPPED")
    endforeach()
endif()
