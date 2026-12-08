#!/usr/bin/env bash
# Set up the five NaCl(aq) replicas run1 ... run5 from the clean input set in 0_data and start them.
# Replica i uses its own packmol configuration (0_data/0_conf_run<i>.gro) and seed (0_data/seeds.txt: gen-seed of
# 1_npt_equi.mdp, ld-seed of the CSVR thermostat in 2_npt_prod.mdp and 4_nvt_prod.mdp). Starts each run with
# `sbatch runMD`; without SLURM use `RUN_CMD=bash ./RUN.sh` (runs one after the other; runMD uses srun, replace
# it by mpirun if needed).
# A run folder that is missing is set up from 0_data; run1 ... run5 shipped with this example hold these inputs
# already. A run folder with output (0_em.log, the log of the first phase) is skipped, never overwritten.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
RUN_CMD=${RUN_CMD:-sbatch}
while read -r run seed; do
    if [[ -e $run/0_em.log ]]; then echo "$run has output, skipped"; continue; fi
    if [[ ! -e $run ]]; then
        mkdir "$run"
        cp 0_data/0_em.mdp 0_data/3_nvt_equi.mdp 0_data/0_topol.top 0_data/runMD "$run/"
        cp "0_data/0_conf_$run.gro" "$run/0_conf.gro"
        for mdp in 1_npt_equi 2_npt_prod 4_nvt_prod; do sed -e "s/SEED/$seed/" "0_data/$mdp.mdp" > "$run/$mdp.mdp"; done
        echo "$run: set up, seed $seed"
    fi
    (cd "$run" && $RUN_CMD runMD)
done < 0_data/seeds.txt
