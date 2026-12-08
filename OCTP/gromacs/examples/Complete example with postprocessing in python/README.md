### Complete GROMACS example with post-processing in Python: NaCl(aq)

Aqueous NaCl, 1100 TIP4P/2005 water molecules and 20 NaCl ion pairs (Madrid-Transport force field, ion
charges +-0.75 e), about 1 mol/kg, at 298.15 K and 1 bar. Five independent replicas, post-processed with
`octp-pp` in [example_use.ipynb](example_use.ipynb). This is the GROMACS counterpart of the LAMMPS complete
example, with the same force field, configurations, seeds and sampling.

**Inputs.** `0_data` holds the clean input set: the `.mdp` files of the phases, numbered in run order (`0_em.mdp`
... `4_nvt_prod.mdp`; `1_npt_equi.mdp`, `2_npt_prod.mdp` and `4_nvt_prod.mdp` with the placeholder `SEED`),
`0_topol.top`, the SLURM script `runMD` (8 MPI ranks, `GMX=/path/to/gmx_mpi`), one packmol configuration per
replica (`0_conf_run<i>.gro`) and the seeds (`seeds.txt`, for the velocities and the CSVR thermostat). The file
names of each phase follow its `.mdp` file (`1_npt_equi.tpr`, `.log`, `.gro`, `.xvg`, ...). `./RUN.sh` sets up
`run1` ... `run5` from it and submits them (`RUN_CMD=bash ./RUN.sh` without SLURM). It starts run folders that
hold only inputs and skips run folders with output. Every output file carries the name of the phase that writes
it (`<n>_<phase>`), as in the LAMMPS complete example. Each replica runs

0. energy minimization (`0_em`),
1. NPT equilibration (`1_npt_equi`),
2. 2 ns NPT production for the mean volume (`2_npt_prod`, C-rescale barostat, CSVR thermostat with `tau_t` 1 ps),
3. a rescale of the final configuration to the mean volume (`gmx editconf -scale`, `3_nvt_start.gro`) and NVT
   equilibration (`3_nvt_equi`, Nose-Hoover),
4. 20 ns NVT production (`4_nvt_prod`, CSVR thermostat (`V-rescale`) with `tau_t` 1 ps, 2 fs) with the OCTP
   Order-n module for the self-diffusivities (`4_nvt_prod_selfdiffusivity.xvg`), Onsager coefficients
   (`4_nvt_prod_onsagercoefficient.xvg`), viscosity (`4_nvt_prod_viscosity.xvg`) and the electrical
   conductivity of the ion dipole with full charges +1 and -1 (`ordern-elec-charges`,
   `4_nvt_prod_electricalconductivity.xvg`),

writes the thermo data of each phase with `gmx energy` to `<n>_<phase>.xvg`, and as validation computes MSDs
(`gmx msd` -> `4_nvt_prod_msd_*.xvg`, `4_nvt_prod_diff_mol_SOL.xvg`) and radial distribution functions
(`gmx rdf` -> `4_nvt_prod_rdf_*.xvg`) from the trajectory (`4_nvt_prod.xtc`, one frame per ns). At the end it
removes the restart files, the energy files (extracted to `.xvg`) and the intermediate start files.

The production thermostat is the same as in the LAMMPS complete example (CSVR, `fix temp/csvr` with a
relaxation time of 1000 fs). The Nose-Hoover `tau_t` of the NVT equilibration is the oscillation period of the
thermostat, while the LAMMPS `Tdamp` is a relaxation time.

**Run folders.** `run1` ... `run5` hold only the inputs of the five replicas for now (inputs that are the same
as in `0_data` are symbolic links): the earlier reference output is removed, because it was made with older inputs.
The new reference output will follow. [example_use.ipynb](example_use.ipynb) and the `postprocessed*.csv` files
still show the results of the earlier runs.

**Post-processing.** [example_use.ipynb](example_use.ipynb) uses `octp-pp`, OCTP 2.0 version (the `OCTP/octp-pp`
submodule, `pip install -e OCTP/octp-pp`). It sets the file names of the phases with `filenames`, reads the unit system (`gromacs`), the molecule counts and the box
volume from the OCTP file headers and the thermo data from `2_npt_prod.xvg` and `4_nvt_prod.xvg`, and computes the
density, pressure, total energy, molality, shear and bulk viscosity, self-diffusivities (with Yeh-Hummer
correction), Onsager coefficients and the electrical conductivity (from the dipole MSD, the Onsager
coefficients and Nernst-Einstein). It stores the results in `postprocessed.csv` (SI units) and
`postprocessed_gromacs_units.csv`.
