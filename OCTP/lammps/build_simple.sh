#!/usr/bin/env bash
# Debug/test build of LAMMPS with the OCTP sources and standard physics packages.
#   - MPI on, OpenMP off
#   - no acceleration packages (no INTEL, KOKKOS, OPENMP, OPT)
#   - no FFTW3 (KSPACE uses the built-in KISS FFT), no HDF5 (no H5MD)
#   - Debug build: -O0 -g3
#
# Usage: ./OCTP/lammps/build_simple.sh [extra cmake arguments...]
# Environment: LAMMPS_DIR (default <repo>/lammps),
#              BUILD_DIR (default $LAMMPS_DIR/build-simple),
#              JOBS (default nproc)
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_ROOT=$(cd "$SCRIPT_DIR/../.." && pwd)
LAMMPS_DIR=${LAMMPS_DIR:-$REPO_ROOT/lammps}
BUILD_DIR=${BUILD_DIR:-$LAMMPS_DIR/build-simple}

source "$SCRIPT_DIR/octp_sync.sh"
octp_sync "$LAMMPS_DIR"

PKGS=(ASPHERE BODY CLASS2 COMPRESS DIPOLE EXTRA-COMMAND EXTRA-COMPUTE EXTRA-DUMP
      EXTRA-FIX EXTRA-MOLECULE EXTRA-PAIR GRANULAR INTERLAYER KSPACE MANYBODY
      MISC MOLECULE MOLFILE RIGID SHOCK TALLY)
pkg_args=()
for p in "${PKGS[@]}"; do pkg_args+=(-D "PKG_$p=yes"); done

cmake -S "$LAMMPS_DIR/cmake" -B "$BUILD_DIR" \
    -D CMAKE_BUILD_TYPE=Debug \
    -D CMAKE_CXX_FLAGS_DEBUG="-O0 -g3 -fno-omit-frame-pointer" \
    -D CMAKE_C_FLAGS_DEBUG="-O0 -g3 -fno-omit-frame-pointer" \
    -D BUILD_MPI=ON \
    -D BUILD_OMP=OFF \
    -D FFT=KISS \
    "${pkg_args[@]}" \
    "$@"

cmake --build "$BUILD_DIR" -j "${JOBS:-$(nproc)}"
echo "Executable: $BUILD_DIR/lmp"
