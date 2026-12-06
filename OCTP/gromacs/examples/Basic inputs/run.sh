#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
GMX_DEFAULT="$SCRIPT_DIR/../../../../gromacs/build-cpu/bin/gmx"
GMX=${GMX:-$GMX_DEFAULT}

cd "$SCRIPT_DIR"
# NVT production run with the OCTP Order-n module (writes the ordern-*.dat files)
"$GMX" grompp -f grompp.mdp -c conf.gro -p topol.top -o nvt_prod.tpr
"$GMX" mdrun -deffnm nvt_prod -ntmpi "${NTMPI:-2}" -ntomp "${NTOMP:-2}"

# Thermo data of the production phase for post-processing: octp-pp reads
# <ensemble>_prod.xvg (npt/nvt/nve) for GROMACS output. Terms absent from the
# energy file (e.g. Volume/Density without pressure coupling) are skipped.
printf "Temperature\nPressure\nPotential\nTotal-Energy\nConserved-En.\nVolume\nDensity\n\n" \
    | "$GMX" energy -f nvt_prod.edr -o nvt_prod.xvg
