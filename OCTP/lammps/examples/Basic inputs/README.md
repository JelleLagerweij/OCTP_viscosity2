### Basic LAMMPS example: equimolar water-methanol

Transport properties of an equimolar water-methanol mixture (1000 SPC/E water and 1000 TraPPE-UA methanol
molecules) at 298 K and 1 atm, computed on the fly with the OCTP 2.0 Order-n fixes:

- self-diffusivities (`fix ordern/diffusivity` -> `selfdiffusivity.dat`) and Onsager coefficients
  (`fix ordern/onsager` -> `onsagercoefficient.dat`) of the molecules, via `compute chunk/atom molecule`,
- shear and bulk viscosity (`fix ordern/viscosity` -> `viscosity.dat`),
- thermal conductivity (`fix ordern/thermal/conductivity` -> `thermconductivity.dat`) and the heat-mass
  cross correlations of the Soret effect (`fix ordern/soret` -> `soret.dat`), via
  `compute centroid/stress/kspace/atom` and `compute heat/flux`,
- the electrical conductivity of the charge dipole (`fix ordern/electrical/conductivity` ->
  `electricalconductivity.dat`, via `compute dipole/charge`). The molecules are neutral, so it holds only
  the bounded intramolecular part.

Files: `data.lmp` (packmol configuration), `forcefield.data` (force field), `simulation.in` (workflow) and
`run.sh` (SLURM script, 8 MPI ranks; `LMP=/path/to/lmp sbatch run.sh`). The workflow in `simulation.in`:

1. minimization and NPT equilibration, then NPT production for the mean volume (`volume.dat`, `density.dat`,
   thermo data in `npt_prod.dat`),
2. a rescale of the box to the mean volume (`change_box`), NVT equilibration and NVT production for the mean
   total energy (`nvt_prod.dat`),
3. a rescale of the velocities to that total energy, then 20 ns NVE production (1 fs timestep) with the OCTP
   fixes (thermo data in `nve_prod.dat`).

As validation, the input also writes the LAMMPS built-in MSDs (`msd_lammps.dat`, one time origin) and the
radial distribution functions (`rdf_lammps.dat`). The output of this input will be added to this folder when
the reference run has finished. Post-process it with `octp-pp` (OCTP 2.0 version, the `OCTP/octp-pp`
submodule), as in the complete example.
