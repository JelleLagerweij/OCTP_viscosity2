### Complete LAMMPS example with post-processing in Python: NaCl(aq)

Aqueous NaCl, 1100 TIP4P/2005 water molecules and 20 NaCl ion pairs (Madrid-Transport force field, ion
charges +-0.75 e), about 1 mol/kg, at 298.15 K and 1 bar. Five independent replicas, post-processed with
`octp-pp` in [example_use.ipynb](example_use.ipynb).

**Inputs.** `0_data` holds the clean input set: `simulation.in` (with the placeholders `REPLICA` and `SEED`),
`0_forcefield.data`, the SLURM script `runMD` (8 MPI ranks, `LMP=/path/to/lmp`), one packmol configuration per
replica (`0_data_run<i>.lmp`) and the velocity seeds (`seeds.txt`). `./RUN.sh` sets up `run1` ... `run5` from it
and submits them (`RUN_CMD=bash ./RUN.sh` without SLURM). It starts run folders that hold only inputs and skips
run folders with output. Each replica runs the phases below, numbered in run order as in the GROMACS complete
example. Every output file carries the name of the phase that writes it (`<n>_<phase>`), and each phase has its
own log (`<n>_<phase>.log`, by the LAMMPS `log` command).

0. minimization (`0_em.log`),
1. NPT equilibration (`1_npt_equi`, Nose-Hoover, 2 fs),
2. 2 ns NPT production for the mean volume (`2_npt_prod`, `fix nph` with the CSVR thermostat `fix temp/csvr`,
   relaxation time 1000 fs; `2_npt_prod_volume.dat`, `2_npt_prod_density.dat`, thermo data in
   `2_npt_prod.dat`),
3. a rescale of the box to the mean volume (`change_box`) and NVT equilibration (`3_nvt_equi`),
4. 20 ns NVT production (`4_nvt_prod`, `fix nve` with the CSVR thermostat `fix temp/csvr`, relaxation time
   1000 fs, the same thermostat as the GROMACS complete example) with the OCTP Order-n fixes for the
   self-diffusivities (`4_nvt_prod_selfdiffusivity.dat`), Onsager coefficients
   (`4_nvt_prod_onsagercoefficient.dat`), viscosity (`4_nvt_prod_viscosity.dat`) and the electrical
   conductivity of the ion dipole with full charges +1 and -1 (`compute dipole/charge`,
   `4_nvt_prod_electricalconductivity.dat`). Thermo data in `4_nvt_prod.dat`. As validation, the MSDs of LAMMPS
   (`compute msd/chunk`, `compute displace/atom`, one time origin) in `4_nvt_prod_msd.dat`, the radial
   distribution functions (`compute rdf`) in `4_nvt_prod_rdf.dat` and a trajectory with one frame per ns in
   `4_nvt_prod.lammpstrj`.

**Run folders.** `run1` ... `run5` hold only the inputs of the five replicas for now (inputs that are the same
as in `0_data` are symbolic links): the earlier reference output is removed, because it was made with older inputs.
The new reference output will follow. [example_use.ipynb](example_use.ipynb) and the `postprocessed*.csv` files
still show the results of the earlier runs.

**Post-processing.** [example_use.ipynb](example_use.ipynb) uses `octp-pp`, OCTP 2.0 version (the `OCTP/octp-pp`
submodule, `pip install -e OCTP/octp-pp`). It sets the file names of the phases with `filenames`, reads the unit system (`real`), the molecule counts and the box
volume from the OCTP file headers, and computes the density, pressure, total energy, molality, shear and bulk
viscosity, self-diffusivities (with Yeh-Hummer correction), Onsager coefficients and the electrical
conductivity (from the dipole MSD, the Onsager coefficients and Nernst-Einstein). It stores the results in
`postprocessed.csv` (SI units) and `postprocessed_real_units.csv`.
