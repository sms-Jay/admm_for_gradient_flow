cmake_minimum_required(VERSION 3.16)
project(nss_trajectory LANGUAGES CXX)

# The main build records its precise source fingerprint for replay. Build the
# E9c driver separately, with the same FFT and nonlinear-solver dependencies.
set(PHASE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../.." CACHE PATH "phase_filed workspace")
set(MBE "${PHASE_ROOT}/MBE/code/2d_order1")
set(PFC "${PHASE_ROOT}/PFC/code/2d_order2")
configure_file("${PFC}/include/FFTSolver.h" "${CMAKE_CURRENT_BINARY_DIR}/PFCTransforms.h" COPYONLY)
find_package(OpenMP REQUIRED COMPONENTS CXX)
add_executable(e9c trajectory.cpp "${MBE}/src/Grid.cpp"
    "${MBE}/src/NonlinearSolver.cpp" "${MBE}/src/lineSearch.cpp"
    "${PFC}/src/NonlinearSolver.cpp" "${PFC}/src/lineSearch.cpp")
target_include_directories(e9c PRIVATE ../include "${CMAKE_CURRENT_BINARY_DIR}"
    "${MBE}/include" "${PFC}/include")
target_compile_features(e9c PRIVATE cxx_std_17)
target_link_libraries(e9c PRIVATE OpenMP::OpenMP_CXX)
if(MSVC)
    target_compile_options(e9c PRIVATE /W4 /utf-8)
else()
    target_compile_options(e9c PRIVATE -Wall -Wextra -Wpedantic)
endif()
