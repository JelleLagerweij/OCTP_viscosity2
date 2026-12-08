#!/bin/bash
#SBATCH --job-name="octp_example"
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --cpus-per-task=1
#SBATCH -t 3-00:00:00
#SBATCH --mem-per-cpu=1G
set -euo pipefail
export OMP_NUM_THREADS=1
echo "Node: $(hostname)  partition: ${SLURM_JOB_PARTITION:-}  $(grep -m1 'model name' /proc/cpuinfo)"
GMX=${GMX:-gmx_mpi}   # GROMACS (MPI) executable with the OCTP Order-n module
TERMS="Temperature\nPressure\nPotential\nKinetic-En.\nTotal-Energy\nConserved-En.\nVolume\nDensity\nEnthalpy\n\n"
run() {  # run <name> <mdp> <start .gro> [checkpoint for velocities]; skipped when finished
  local name=$1 mdp=$2 gro=$3 cpt=${4:-}
  [[ -f $name.gro ]] && return
  [[ -f $name.tpr ]] || "$GMX" grompp -f "$mdp" -c "$gro" ${cpt:+-t "$cpt"} -p topol.top -o "$name.tpr" -maxwarn 0
  srun --cpu-bind=cores "$GMX" mdrun -deffnm "$name" -ntomp 1 -cpi "$name.cpt"
  [[ $mdp == em.mdp ]] || printf "$TERMS" | "$GMX" energy -f "$name.edr" -o "$name.xvg"
}

run em       em.mdp       conf.gro
run npt_equi npt_equi.mdp em.gro
run npt_prod npt_prod.mdp npt_equi.gro npt_equi.cpt

# rescale the final NPT configuration to the mean NPT-production volume (as change_box in LAMMPS)
if [[ ! -f nvt_start.gro ]]; then
  volume_col=$(grep '^@ s[0-9]* legend "Volume"' npt_prod.xvg | sed -E 's/^@ s([0-9]+).*/\1/')
  mean_l=$(awk -v c=$((volume_col + 2)) '!/^[#@]/ {s += $c; n++} END {printf "%.6f", (s / n)^(1/3)}' npt_prod.xvg)
  last_l=$(tail -n 1 npt_prod.gro | awk '{print $1}')
  scale=$(awk -v a="$mean_l" -v b="$last_l" 'BEGIN {printf "%.8f", a / b}')
  "$GMX" editconf -f npt_prod.gro -o nvt_start.gro -scale "$scale" "$scale" "$scale"
fi

run nvt_equi nvt_equi.mdp nvt_start.gro
run nvt_prod nvt_prod.mdp nvt_equi.gro nvt_equi.cpt

# NVE start, as "velocity scale" in LAMMPS: scale the velocities of the last NVT frame so that the total
# energy equals the mean NVT total energy. The frame goes through .g96 (text, 9 decimals) to scale the
# velocities and back to .trr, read by grompp -t (with the atom names from nvt_prod.gro).
if [[ ! -f nve_start.trr ]]; then
  col() { grep "^@ s[0-9]* legend \"$1\"" nvt_prod.xvg | sed -E 's/^@ s([0-9]+).*/\1/'; }
  etot=$(awk -v c=$(($(col "Total Energy") + 2)) '!/^[#@]/ {s += $c; n++} END {printf "%.10g", s / n}' nvt_prod.xvg)
  last=$(awk '!/^[#@]/ {l = $0} END {print l}' nvt_prod.xvg)
  epot=$(echo "$last" | awk -v c=$(($(col "Potential") + 2)) '{print $c}')
  ekin=$(echo "$last" | awk -v c=$(($(col "Kinetic En.") + 2)) '{print $c}')
  scale=$(awk -v e="$etot" -v p="$epot" -v k="$ekin" 'BEGIN {printf "%.12f", sqrt((e - p) / k)}')
  echo "NVE start: mean NVT Etot $etot, last Epot $epot, last Ekin $ekin kJ/mol: velocity scale $scale"
  echo 0 | "$GMX" trjconv -f nvt_prod.cpt -s nvt_prod.tpr -o nve_raw.g96
  awk -v s="$scale" '/^VELOCITY/ {v = 1; print; next} /^END/ {v = 0}
    v {n = length($0) - 45; printf "%s%15.9f%15.9f%15.9f\n", substr($0, 1, n),
       s * substr($0, n + 1, 15), s * substr($0, n + 16, 15), s * substr($0, n + 31, 15); next} {print}' \
    nve_raw.g96 > nve_scaled.g96
  echo 0 | "$GMX" trjconv -f nve_scaled.g96 -s nvt_prod.tpr -o nve_start.trr
fi
run nve_prod nve_prod.mdp nvt_prod.gro nve_start.trr

# gmx msd validation (multiple time origins every 10 ps, lags up to 2 ns) on the 1 ps xtc
"$GMX" msd -f nve_prod.xtc -s nve_prod.tpr -sel 'resname SOL and name OW' 'resname MET and name OM' \
    -o msd_gmx_sites.xvg -trestart 10 -maxtau 2000
"$GMX" msd -f nve_prod.xtc -s nve_prod.tpr -sel 'resname SOL' -mol diff_mol_SOL.xvg \
    -o msd_gmx_SOL_com.xvg -trestart 10 -maxtau 2000
"$GMX" msd -f nve_prod.xtc -s nve_prod.tpr -sel 'resname MET' -mol diff_mol_MET.xvg \
    -o msd_gmx_MET_com.xvg -trestart 10 -maxtau 2000

# gmx rdf: same pairs (Ow-Ow, Ow-Om, Om-Om, C3-C3), bin width (0.05 A) and range (10 A) as the LAMMPS compute rdf
RDF="-f nve_prod.xtc -s nve_prod.tpr -bin 0.005 -rmax 1.0"
"$GMX" rdf $RDF -ref 'name OW' -sel 'name OW' 'name OM' -o rdf_gmx_OW.xvg
"$GMX" rdf $RDF -ref 'name OM' -sel 'name OM' -o rdf_gmx_OM.xvg
"$GMX" rdf $RDF -ref 'name C' -sel 'name C' -o rdf_gmx_C.xvg
