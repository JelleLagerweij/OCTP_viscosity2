#!/usr/bin/env bash
# Set up the five NaCl(aq) replicas run1 ... run5 from the clean input set in 0_data and start them.
# Replica i uses its own packmol configuration (0_data/0_data_run<i>.lmp) and velocity seed (0_data/seeds.txt).
# Starts each run with `sbatch runMD`; without SLURM use `RUN_CMD=bash ./RUN.sh` (runs one after the other).
# A run folder that is missing is set up from 0_data; run1 ... run5 shipped with this example hold these inputs
# already. A run folder with output (0_em.log, the log of the first phase) is skipped, never overwritten.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
RUN_CMD=${RUN_CMD:-sbatch}
while read -r run seed; do
    if [[ -e $run/0_em.log ]]; then echo "$run has output, skipped"; continue; fi
    if [[ ! -e $run ]]; then
        mkdir "$run"
        cp 0_data/0_forcefield.data 0_data/runMD "$run/"
        cp "0_data/0_data_$run.lmp" "$run/0_data.lmp"
        sed -e "s/REPLICA/${run#run}/; s/SEED/$seed/g" 0_data/simulation.in > "$run/simulation.in"
        echo "$run: set up, seed $seed"
    fi
    (cd "$run" && $RUN_CMD runMD)
done < 0_data/seeds.txt
