#!/usr/bin/env bash
# Configure using the local toolchain. Pass additional CMake arguments after the build path.
set -euo pipefail
src=$(cd "$(dirname "$0")/../.." && pwd)
if [[ ${1:-} == --source ]]; then
    src=${2:?missing ABACUS source directory}
    shift 2
fi
build=${1:?usage: build.sh [--source DIR] BUILD_DIR [CMAKE_OPTIONS...]}
shift
cmake -S "$src" -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DENABLE_LCAO=ON -DENABLE_MPI=ON -DENABLE_OPENMP=ON -DENABLE_ELPA=OFF \
    -DENABLE_LIBRI=OFF -DENABLE_LIBXC=ON -DBUILD_TESTING=OFF "$@"
cmake --build "$build" --parallel "${BUILD_JOBS:-4}"
sha256sum "$build/abacus_basic_para"
