In this example, transport properties of an equimolar mixture of water and methanol are computed at 298 K and 1 atm using the OCTP plugin:
- Self-diffusivity (`fix ordern/diffusivity`) and multicomponent Onsager coefficients (`fix ordern/onsager`) via molecular `compute chunk/atom`
- Shear and bulk viscosity (`fix ordern/viscosity`, including both `MSD_all` and Method 2 `MSD_all2`)
- Thermal conductivity (`fix ordern/thermal/conductivity`) and Soret/Dufour heat-mass cross-correlations (`fix ordern/soret`) via `compute centroid/stress/kspace/atom` + `compute heat/flux`
- Electrical conductivity (`fix ordern/electrical/conductivity`) via `compute dipole/charge` (including a commented option for overriding per-type charges)

The TraPPE united-atom force field is used for methanol combined with the SPC/E water model (`forcefield.data`), with 250 water and 250 methanol molecules (`data.system`) and simulation workflow in `simulation.in`.

This example was tested on LAMMPS (30 Sep 2026 - Update 1).
