#!/usr/bin/env bash
# Optimized production build of LAMMPS with the OCTP sources and full package set.
#   - MPI on, OpenMP on
#   - acceleration packages INTEL (cpu, threads), KOKKOS (Serial backend), OPENMP, OPT
#   - FFTW3 for KSPACE and KOKKOS, HDF5 via H5MD
#   - Release build: -O3
#
# Usage: ./OCTP/lammps/build_full.sh [extra cmake arguments...]
# Environment: LAMMPS_DIR (default <repo>/lammps),
#              BUILD_DIR (default $LAMMPS_DIR/build-full),
#              JOBS (default nproc)
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_ROOT=$(cd "$SCRIPT_DIR/../.." && pwd)
LAMMPS_DIR=${LAMMPS_DIR:-$REPO_ROOT/lammps}
BUILD_DIR=${BUILD_DIR:-$LAMMPS_DIR/build-full}

source "$SCRIPT_DIR/octp_sync.sh"
octp_sync "$LAMMPS_DIR"

PKGS=(ASPHERE BODY CLASS2 COMPRESS DIPOLE EXTRA-COMMAND EXTRA-COMPUTE EXTRA-DUMP
      EXTRA-FIX EXTRA-MOLECULE EXTRA-PAIR GRANULAR H5MD INTEL INTERLAYER KOKKOS
      KSPACE MANYBODY MISC MOLECULE MOLFILE OPENMP OPT RIGID SHOCK TALLY)
pkg_args=()
for p in "${PKGS[@]}"; do pkg_args+=(-D "PKG_$p=yes"); done

cmake -S "$LAMMPS_DIR/cmake" -B "$BUILD_DIR" \
    -D CMAKE_BUILD_TYPE=Release \
    -D BUILD_MPI=ON \
    -D BUILD_OMP=ON \
    -D FFT=FFTW3 \
    -D FFT_KOKKOS=FFTW3 \
    -D INTEL_ARCH=cpu \
    -D INTEL_LRT_MODE=threads \
    -D Kokkos_ENABLE_SERIAL=ON \
    "${pkg_args[@]}" \
    "$@"

cmake --build "$BUILD_DIR" -j "${JOBS:-$(nproc)}"
echo "Executable: $BUILD_DIR/lmp"
