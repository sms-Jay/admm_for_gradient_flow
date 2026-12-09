cmake_minimum_required(VERSION 3.16)
project(phase_field_experiments LANGUAGES CXX)
set(PHASE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/.." CACHE PATH "phase_filed workspace")
set(MBE "${PHASE_ROOT}/MBE/code/2d_order1")
set(PFC "${PHASE_ROOT}/PFC/code/2d_order2")
configure_file("${PFC}/include/FFTSolver.h" "${CMAKE_CURRENT_BINARY_DIR}/generated/PFCTransforms.h" COPYONLY)
set(EXPERIMENT_FINGERPRINT "")
foreach(INPUT_FILE IN ITEMS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Experiment.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/Experiment.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/CMakeLists.txt"
    "${MBE}/include/Grid.h" "${MBE}/src/Grid.cpp"
    "${MBE}/include/NonlinearSolver.h" "${MBE}/src/NonlinearSolver.cpp"
    "${MBE}/include/lineSearch.h" "${MBE}/src/lineSearch.cpp"
    "${PFC}/include/FFTSolver.h" "${PFC}/src/NonlinearSolver.cpp" "${PFC}/src/lineSearch.cpp")
    file(SHA256 "${INPUT_FILE}" INPUT_HASH)
    string(APPEND EXPERIMENT_FINGERPRINT "${INPUT_HASH}\n")
endforeach()
string(SHA256 EXPERIMENT_SOURCE_HASH "${EXPERIMENT_FINGERPRINT}")
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/source.sha256" "${EXPERIMENT_SOURCE_HASH}\n")
find_package(OpenMP REQUIRED COMPONENTS CXX)
add_executable(phase_experiment src/main.cpp src/Experiment.cpp
    "${MBE}/src/Grid.cpp" "${MBE}/src/NonlinearSolver.cpp" "${MBE}/src/lineSearch.cpp"
    "${PFC}/src/NonlinearSolver.cpp" "${PFC}/src/lineSearch.cpp")
target_include_directories(phase_experiment PRIVATE include "${CMAKE_CURRENT_BINARY_DIR}/generated" "${MBE}/include" "${PFC}/include")
target_compile_definitions(phase_experiment PRIVATE EXPERIMENT_SOURCE_HASH="${EXPERIMENT_SOURCE_HASH}"
    EXPERIMENT_DEFAULT_OUTPUT_DIRECTORY="${CMAKE_CURRENT_SOURCE_DIR}/results/_manual")
target_compile_features(phase_experiment PRIVATE cxx_std_17)
target_link_libraries(phase_experiment PRIVATE OpenMP::OpenMP_CXX)
if(MSVC)
    target_compile_options(phase_experiment PRIVATE /W4 /utf-8)
else()
    target_compile_options(phase_experiment PRIVATE -Wall -Wextra -Wpedantic)
endif()

include(CTest)
if(BUILD_TESTING)
    add_test(NAME shared_experiment_targets COMMAND phase_experiment --self_check true)
endif()
