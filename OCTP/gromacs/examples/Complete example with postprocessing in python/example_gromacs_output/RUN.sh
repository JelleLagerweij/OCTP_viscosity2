#!/usr/bin/env bash
# Set up and run 5 independent runs (different velocity seeds) of the GROMACS OCTP example.
# Locally the runs are executed one after the other; on a cluster use `sbatch runMD` instead
# of `bash runMD`. NTOMP (default 1) sets the OpenMP threads per run.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
for i in 1 2 3 4 5; do
    mkdir -p "run$i"
    cp input/conf.gro input/topol.top input/npt_prod.mdp input/nvt_prod.mdp input/runMD "run$i/"
    seed=$(shuf -i 1-100000 -n 1)
    sed -i "s/VALUE/$seed/" "run$i/npt_prod.mdp"
    sed -i "s/JOB_NAME/octp_gromacs_run_$i/" "run$i/runMD"
    echo "run $i: seed $seed"
    (cd "run$i" && bash runMD > runMD.out 2>&1)
done
