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

# ---------------------------------------------------------------- the library
add_library(michi2_core STATIC
    src/library.cpp src/channels.cpp src/linear.cpp src/constraint.cpp src/legacy.cpp src/search.cpp)
target_include_directories(michi2_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include ${CMAKE_CURRENT_SOURCE_DIR}/third_party/exprtk)
target_link_libraries(michi2_core PUBLIC cminpack)
find_package(Threads REQUIRED)
target_link_libraries(michi2_core PUBLIC Threads::Threads)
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
add_executable(michi2-core apps/michi2_core.cpp)
target_link_libraries(michi2-core PRIVATE michi2_core)
set_target_properties(michi2-core PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")
install(TARGETS michi2-core RUNTIME DESTINATION bin)

# ---------------------------------------------------------------- the tests
if(MICHI2_BUILD_TESTS)
    foreach(test IN ITEMS test_library test_channels test_linear test_constraint test_search test_turns)
        add_executable(${test} tests/${test}.cpp)
        target_link_libraries(${test} PRIVATE michi2_core)
        if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
            target_compile_options(${test} PRIVATE -ffp-contract=off)
        endif()
        add_test(NAME ${test} COMMAND ${test})
    endforeach()
endif()
