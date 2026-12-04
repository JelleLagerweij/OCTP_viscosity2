#!/usr/bin/env bash
# Minimal LAMMPS + OCTP build without optional packages.
# Verifies that all OCTP styles compile against core LAMMPS alone.
#
# Usage: ./OCTP/lammps/build_minimal.sh [extra cmake arguments...]
# Environment: LAMMPS_DIR (default <repo>/lammps),
#              BUILD_DIR (default $LAMMPS_DIR/build-minimal),
#              JOBS (default nproc)
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_ROOT=$(cd "$SCRIPT_DIR/../.." && pwd)
LAMMPS_DIR=${LAMMPS_DIR:-$REPO_ROOT/lammps}
BUILD_DIR=${BUILD_DIR:-$LAMMPS_DIR/build-minimal}

source "$SCRIPT_DIR/octp_sync.sh"
octp_sync "$LAMMPS_DIR"

cmake -S "$LAMMPS_DIR/cmake" -B "$BUILD_DIR" \
    -D CMAKE_BUILD_TYPE=RelWithDebInfo \
    -D BUILD_MPI=ON \
    -D BUILD_OMP=OFF \
    -D FFT=KISS \
    "$@"

cmake --build "$BUILD_DIR" -j "${JOBS:-$(nproc)}"
echo "Executable: $BUILD_DIR/lmp"
