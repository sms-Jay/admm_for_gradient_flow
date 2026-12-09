#!/bin/bash
# Build the E4 executable with a C++17/OpenMP compiler. CMake is optional.
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
build=build
if [[ -f ../../MBE/code/3d_order2/CMakeLists.txt ]]; then
    cd ../..
    build=experiment/build/mbe-e4-linux
fi
cxx=${CXX:-g++}
if ! command -v "$cxx" >/dev/null; then
    printf 'Cannot find %s. Load a C++17/OpenMP compiler, such as GCC 9 or newer.\n' "$cxx" >&2
    exit 2
fi

order1=MBE/code/3d_order1
order2=MBE/code/3d_order2
mkdir -p -- "$build"
temporary=$(mktemp "$build/.mbe3d_order2.XXXXXXXX")
trap 'rm -f -- "$temporary"' EXIT
link_flags=()
if [[ ${E4_STATIC:-0} == 1 ]]; then
    link_flags=(-static)
fi

if ! "$cxx" -O3 -std=c++17 -fopenmp -DMBE_SPATIAL_DIM=3 \
    -I"$order1/include" -I"$order2/include" \
    "$order1/src/Grid.cpp" "$order1/src/NonlinearSolver.cpp" "$order1/src/lineSearch.cpp" \
    "$order1/src/InitialCondition.cpp" "$order1/src/ADMMSolver.cpp" \
    "$order2/src/BDF2Solver.cpp" "$order2/src/main.cpp" \
    "${link_flags[@]}" -o "$temporary"; then
    printf 'E4 requires C++17 std::filesystem and OpenMP. Use a compiler such as GCC 9 or newer.\n' >&2
    exit 2
fi
chmod +x -- "$temporary"
mv -f -- "$temporary" "$build/mbe3d_order2"
