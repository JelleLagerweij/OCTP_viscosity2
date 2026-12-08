#!/bin/bash
#SBATCH --job-name="octp_example"
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --cpus-per-task=1
#SBATCH -t 7-00:00:00
#SBATCH --mem-per-cpu=1G
set -euo pipefail
export OMP_NUM_THREADS=1
echo "Node: $(hostname)  partition: ${SLURM_JOB_PARTITION:-}  $(grep -m1 'model name' /proc/cpuinfo)"
LMP=${LMP:-lmp}   # LAMMPS executable with the OCTP package
srun --cpu-bind=cores "$LMP" -i simulation.in -sf omp -pk omp 1
