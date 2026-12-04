#!/usr/bin/env bash
# CPU build of GROMACS with the OCTP Order-n module.
#   - Thread-MPI + OpenMP enabled by default (produces $BUILD_DIR/bin/gmx,
#     supporting multi-rank DD via `gmx mdrun -ntmpi N -ntomp M`; pass
#     `-DGMX_MPI=ON` to build `gmx_mpi` against an external MPI library)
#   - GPU acceleration disabled (`-DGMX_GPU=OFF`)
#   - Uses system FFTW3f when installed, falling back to GROMACS's built-in pocketfft
#
# Usage: ./OCTP/gromacs/build_cpu.sh [extra cmake arguments...]
# Environment: GROMACS_DIR (default <repo>/gromacs),
#              BUILD_DIR   (default $GROMACS_DIR/build-cpu),
#              JOBS        (default nproc)
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_ROOT=$(cd "$SCRIPT_DIR/../.." && pwd)
GROMACS_DIR=${GROMACS_DIR:-$REPO_ROOT/gromacs}
BUILD_DIR=${BUILD_DIR:-$GROMACS_DIR/build-cpu}

source "$SCRIPT_DIR/octp_sync.sh"
octp_sync "$GROMACS_DIR"

GEN_ARGS=()
if command -v ninja >/dev/null 2>&1 && [[ ! -f "$BUILD_DIR/Makefile" ]]; then
    GEN_ARGS=(-G Ninja)
fi

FFT_LIB="pocketfft"
if [[ -f /usr/include/fftw3.h || -f /usr/local/include/fftw3.h ]]; then
    FFT_LIB="fftw3"
fi

cmake "${GEN_ARGS[@]}" -S "$GROMACS_DIR" -B "$BUILD_DIR" \
    -D CMAKE_BUILD_TYPE=Release \
    -D GMX_GPU=OFF \
    -D GMX_OPENMP=ON \
    -D GMX_FFT_LIBRARY="$FFT_LIB" \
    -D GMX_OPENMP_MAX_THREADS=128 \
    -D BUILD_TESTING=OFF \
    "$@"

cmake --build "$BUILD_DIR" -j "${JOBS:-$(nproc)}"
echo "Executable(s) in: $BUILD_DIR/bin/"
