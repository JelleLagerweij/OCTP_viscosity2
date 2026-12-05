### Complete GROMACS example with post-processing in Python

Aqueous NaCl (384 SOL, 12 NA, 12 CL, SPC/E) at 298.15 K and 1 bar, in five independent runs, post-processed
with `octp-pp` in [example_use.ipynb](example_use.ipynb). This is the GROMACS counterpart of the LAMMPS
complete example.

**Generate the data** (about 1.2 ns of MD per run):

```bash
cd example_gromacs_output
NTOMP=1 ./RUN.sh            # creates run1 ... run5 with random velocity seeds
```

Each run (`input/runMD`, also usable with `sbatch`) performs

1. `npt_prod`: 200 ps NPT (C-rescale) for the density,
2. a rescale of the final configuration to the mean NPT volume (`gmx editconf -scale`),
3. `nvt_prod`: 1 ns NVT production with the OCTP Order-n module, writing `selfdiffusivity.dat`,
   `onsagercoefficient.dat`, `viscosity.dat` and `electricalconductivity.dat`,

and extracts the thermo data of both phases with `gmx energy` into `npt_prod.xvg` and `nvt_prod.xvg`
(temperature, pressure, potential/total/conserved energy, volume, density).

**Post-process** with `octp-pp` (OCTP 2.0 branch, the `OCTP/octp-pp` submodule): it reads the unit system
(`gromacs`), species molecule counts and box volume from the OCTP file headers and the thermo data from the
`.xvg` files, and computes density, pressure, energies, molality, viscosity, self-diffusivities (with
Yeh-Hummer correction), Onsager coefficients and the electrical conductivity (directly from the dipole MSD
and from the Onsager coefficients / Nernst-Einstein). Results are stored in SI units (`postprocessed.csv`)
and, as an example of `output_units`, in GROMACS units (`postprocessed_gromacs_units.csv`).
