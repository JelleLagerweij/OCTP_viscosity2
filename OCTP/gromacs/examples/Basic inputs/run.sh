#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
GMX_DEFAULT="$SCRIPT_DIR/../../../../gromacs/build-cpu/bin/gmx"
GMX=${GMX:-$GMX_DEFAULT}

cd "$SCRIPT_DIR"
"$GMX" grompp -f grompp.mdp -c conf.gro -p topol.top -o topol.tpr
"$GMX" mdrun -deffnm topol -ntmpi "${NTMPI:-2}" -ntomp "${NTOMP:-2}"
