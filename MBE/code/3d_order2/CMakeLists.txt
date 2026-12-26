cmake_minimum_required(VERSION 3.16)
project(mbe3d_order2 LANGUAGES CXX)

set(ORDER1 ../3d_order1)
add_library(mbe3d_order2_core STATIC
    ${ORDER1}/src/Grid.cpp
    ${ORDER1}/src/NonlinearSolver.cpp
    ${ORDER1}/src/lineSearch.cpp
    ${ORDER1}/src/InitialCondition.cpp
    ${ORDER1}/src/ADMMSolver.cpp
    src/BDF2Solver.cpp)
target_sources(mbe3d_order2_core PRIVATE ../SecADMMSolver.h ../../../common/SecantADMM.h)
target_include_directories(mbe3d_order2_core PUBLIC ${ORDER1}/include include)
target_compile_features(mbe3d_order2_core PUBLIC cxx_std_17)
target_compile_definitions(mbe3d_order2_core PUBLIC MBE_SPATIAL_DIM=3)

option(MBE_ENABLE_OPENMP "Enable OpenMP parallel computation" ON)
if(MBE_ENABLE_OPENMP)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
    target_link_libraries(mbe3d_order2_core PUBLIC OpenMP::OpenMP_CXX)
endif()

add_executable(mbe3d_order2 src/main.cpp)
target_compile_definitions(mbe3d_order2 PRIVATE
    PHASE_DEFAULT_OUTPUT_DIRECTORY="${CMAKE_CURRENT_SOURCE_DIR}/../../doc/3d_order2/results/run")
target_link_libraries(mbe3d_order2 PRIVATE mbe3d_order2_core)
foreach(target IN ITEMS mbe3d_order2_core mbe3d_order2)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /utf-8)
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
endforeach()

include(CTest)
if(BUILD_TESTING)
    add_executable(mbe3d_order2_tests tests/solverTests.cpp)
    target_link_libraries(mbe3d_order2_tests PRIVATE mbe3d_order2_core)
    add_test(NAME mbe3d_order2_tests COMMAND mbe3d_order2_tests)
endif()
