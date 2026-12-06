In this example, transport properties of an aqueous NaCl electrolyte (`384 SOL`, `12 NA`, `12 CL` in a `2.30 nm` periodic cube at `298.15 K`) are computed on the fly in GROMACS using the OCTP `ordern` module:

- Self-diffusivity (`ordern-diffusivity = yes` $\rightarrow$ `selfdiffusivity.dat`) for `SOL`, `NA`, and `CL`
- Multicomponent barycentric Onsager coefficients (`ordern-onsager = yes` $\rightarrow$ `onsagercoefficient.dat`) for all 6 upper-triangular species pairs
- Electrical conductivity (`ordern-elec-cond = yes` $\rightarrow$ `electricalconductivity.dat`) from the collective unwrapped dipole moment
- Shear and bulk viscosity (`ordern-viscosity = yes` $\rightarrow$ `viscosity.dat`, including `MSD_off`, `MSD_all`, Franco & Firoozabadi `MSD_all2`, and mean-subtracted `MSD_bulkvisc`)

Run via `./run.sh` (uses `gromacs/build-cpu/bin/gmx` by default, or override with `GMX=/path/to/gmx ./run.sh`).

`run.sh` names the production run `nvt_prod` and extracts its thermo data with `gmx energy` into `nvt_prod.xvg` (temperature, pressure, potential/total/conserved energy). The post-processing package `octp-pp` (OCTP 2.0 branch) reads `<ensemble>_prod.xvg` for GROMACS output, so for workflows with separate phases write `npt_prod.xvg`, `nvt_prod.xvg` and `nve_prod.xvg` the same way (e.g. for the density of the NPT phase or the energy conservation of an NVE phase). Note that the Order-n module requires a constant box volume, so the transport properties themselves come from the NVT or NVE phase.
