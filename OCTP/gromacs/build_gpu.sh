#!/usr/bin/env bash
# GPU-enabled build of GROMACS with the OCTP Order-n module.
#   - Auto-selects GMX_GPU backend (CUDA, HIP, SYCL, or OpenCL) unless overridden
#     by GMX_GPU_BACKEND or an explicit `-DGMX_GPU=...` argument
#   - Thread-MPI + OpenMP enabled by default (pass `-DGMX_MPI=ON` for external MPI)
#
# Usage: ./OCTP/gromacs/build_gpu.sh [extra cmake arguments...]
# Environment: GROMACS_DIR     (default <repo>/gromacs),
#              BUILD_DIR       (default $GROMACS_DIR/build-gpu),
#              GMX_GPU_BACKEND (default auto-detected: CUDA / HIP / SYCL / OpenCL),
#              JOBS            (default nproc)
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_ROOT=$(cd "$SCRIPT_DIR/../.." && pwd)
GROMACS_DIR=${GROMACS_DIR:-$REPO_ROOT/gromacs}
BUILD_DIR=${BUILD_DIR:-$GROMACS_DIR/build-gpu}

source "$SCRIPT_DIR/octp_sync.sh"
octp_sync "$GROMACS_DIR"

if [[ -n "${GMX_GPU_BACKEND:-}" ]]; then
    GPU_BACKEND="$GMX_GPU_BACKEND"
elif command -v nvcc >/dev/null 2>&1 || [[ -x /usr/local/cuda/bin/nvcc ]]; then
    GPU_BACKEND="CUDA"
elif command -v hipcc >/dev/null 2>&1 || [[ -x /opt/rocm/bin/hipcc ]]; then
    GPU_BACKEND="HIP"
elif command -v acpp >/dev/null 2>&1 || command -v icpx >/dev/null 2>&1; then
    GPU_BACKEND="SYCL"
elif [[ -f /usr/include/CL/cl.h ]]; then
    GPU_BACKEND="OpenCL"
else
    GPU_BACKEND="CUDA"
fi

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
    -D GMX_GPU="$GPU_BACKEND" \
    -D GMX_OPENMP=ON \
    -D GMX_OPENMP_MAX_THREADS=128 \
    -D GMX_FFT_LIBRARY="$FFT_LIB" \
    -D BUILD_TESTING=OFF \
    "$@"

cmake --build "$BUILD_DIR" -j "${JOBS:-$(nproc)}"
echo "Executable(s) in: $BUILD_DIR/bin/"
