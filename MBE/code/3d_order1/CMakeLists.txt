cmake_minimum_required(VERSION 3.16)
project(mbe3d LANGUAGES CXX)

add_library(mbe3d_core STATIC
    src/Grid.cpp src/NonlinearSolver.cpp src/lineSearch.cpp
    src/ADMMSolver.cpp src/PSDSolver.cpp src/InitialCondition.cpp)
target_sources(mbe3d_core PRIVATE ../SecADMMSolver.h ../../../common/SecantADMM.h)
target_include_directories(mbe3d_core PUBLIC include)
target_compile_features(mbe3d_core PUBLIC cxx_std_17)
set_target_properties(mbe3d_core PROPERTIES CXX_EXTENSIONS OFF)

option(MBE_ENABLE_OPENMP "Enable OpenMP parallel computation" ON)
if(MBE_ENABLE_OPENMP)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
    target_link_libraries(mbe3d_core PUBLIC OpenMP::OpenMP_CXX)
endif()

add_executable(mbe3d src/main.cpp)
target_compile_definitions(mbe3d PRIVATE
    PHASE_DEFAULT_OUTPUT_DIRECTORY="${CMAKE_CURRENT_SOURCE_DIR}/../../doc/3d_order1/results/run")
target_link_libraries(mbe3d PRIVATE mbe3d_core)
foreach(target IN ITEMS mbe3d_core mbe3d)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /utf-8)
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
endforeach()

include(CTest)
if(BUILD_TESTING)
    add_executable(mbe3d_tests tests/solverTests.cpp)
    target_link_libraries(mbe3d_tests PRIVATE mbe3d_core)
    add_test(NAME mbe3d_tests COMMAND mbe3d_tests)
endif()
