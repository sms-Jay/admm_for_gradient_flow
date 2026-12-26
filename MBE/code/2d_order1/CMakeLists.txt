cmake_minimum_required(VERSION 3.16)
project(mbe2d LANGUAGES CXX)

add_library(mbe2d_core STATIC
    src/Grid.cpp
    src/NonlinearSolver.cpp
    src/lineSearch.cpp
    src/ADMMSolver.cpp
    src/PSDSolver.cpp
    src/InitialCondition.cpp
)
target_sources(mbe2d_core PRIVATE ../SecADMMSolver.h ../../../common/SecantADMM.h)
target_include_directories(mbe2d_core PUBLIC include)
target_compile_features(mbe2d_core PUBLIC cxx_std_17)
set_target_properties(mbe2d_core PROPERTIES CXX_EXTENSIONS OFF)

add_executable(mbe2d src/main.cpp)
target_compile_definitions(mbe2d PRIVATE
    PHASE_DEFAULT_OUTPUT_DIRECTORY="${CMAKE_CURRENT_SOURCE_DIR}/../../doc/2d_order1/results")
target_link_libraries(mbe2d PRIVATE mbe2d_core)
add_executable(mbe2d_experiments src/experiment_main.cpp)
target_link_libraries(mbe2d_experiments PRIVATE mbe2d_core)

option(MBE_ENABLE_OPENMP "Enable OpenMP parallel computation" ON)
if(MBE_ENABLE_OPENMP)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
    target_link_libraries(mbe2d_core PUBLIC OpenMP::OpenMP_CXX)
endif()

foreach(target IN ITEMS mbe2d_core mbe2d mbe2d_experiments)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /utf-8)
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    set_target_properties(${target} PROPERTIES CXX_EXTENSIONS OFF)
endforeach()

include(CTest)
if(BUILD_TESTING)
    add_executable(mbe2d_line_search_tests tests/lineSearchTests.cpp)
    target_link_libraries(mbe2d_line_search_tests PRIVATE mbe2d_core)
    add_test(NAME mbe2d_line_search_tests COMMAND mbe2d_line_search_tests)
    add_executable(mbe2d_nss_tests tests/nssTests.cpp)
    target_link_libraries(mbe2d_nss_tests PRIVATE mbe2d_core)
    add_test(NAME mbe2d_nss_tests COMMAND mbe2d_nss_tests)
endif()
