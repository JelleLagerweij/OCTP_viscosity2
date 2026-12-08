### Basic GROMACS example: equimolar water-methanol

Transport properties of an equimolar water-methanol mixture (1000 SPC/E water and 1000 TraPPE-UA methanol
molecules) at 298 K and 1 bar, computed on the fly with the OCTP 2.0 Order-n module of GROMACS. This is the
GROMACS counterpart of the LAMMPS basic example, with the same force field, configuration and sampling:

- self-diffusivities (`ordern-diffusivity` -> `selfdiffusivity.dat`) and Onsager coefficients
  (`ordern-onsager` -> `onsagercoefficient.dat`) of the molecules,
- shear and bulk viscosity (`ordern-viscosity` -> `viscosity.dat`),
- the electrical conductivity of the charge dipole (`ordern-elec-cond` -> `electricalconductivity.dat`). The
  molecules are neutral, so it holds only the bounded intramolecular part.

Inputs: `conf.gro` (packmol configuration), `topol.top`, the `.mdp` files of the phases, and `run.sh`
(SLURM script, 8 MPI ranks; `GMX=/path/to/gmx_mpi sbatch run.sh`), which runs

1. energy minimization (`em`) and NPT equilibration (`npt_equi`),
2. NPT production for the mean volume (`npt_prod`) and a rescale of the final configuration to that volume
   (`gmx editconf -scale`),
3. NVT equilibration and production for the mean total energy (`nvt_equi`, `nvt_prod`),
4. a rescale of the velocities to that total energy (via `nve_raw.g96` and `nve_scaled.g96`), then 20 ns NVE
   production (`nve_prod`, 1 fs timestep) with the OCTP Order-n module,

and writes the thermo data of each phase with `gmx energy` to `<phase>.xvg`. `octp-pp` (OCTP 2.0 version, the
`OCTP/octp-pp` submodule) reads `npt_prod.xvg`, `nvt_prod.xvg` and `nve_prod.xvg`. As validation, `run.sh`
also computes MSDs (`gmx msd` -> `msd_gmx_*.xvg`, `diff_mol_*.xvg`) and radial distribution functions
(`gmx rdf` -> `rdf_gmx_*.xvg`) from the trajectory.

This folder holds the complete output of one run. The trajectory `nve_prod.xtc` (430 MB) and the backup
checkpoints `*_prev.cpt` are not included. The `step*.pdb` files are GROMACS warning dumps of the energy
minimization of the packmol configuration.
