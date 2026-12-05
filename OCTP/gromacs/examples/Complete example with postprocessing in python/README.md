### Postprocessing GROMACS OCTP Order-$n$ Output in Python

The `.dat` files written by GROMACS (`selfdiffusivity.dat`, `onsagercoefficient.dat`, `electricalconductivity.dat`, `viscosity.dat`) follow the same `#Time` and `MSD__*` column layout as the LAMMPS OCTP package (`pip install octp-pp`, https://pypi.org/project/octp-pp/).

A self-contained Python postprocessing script is also provided in [postprocess_ordern.py](postprocess_ordern.py), which automatically identifies diffusive (`log-log` slope $\approx 1$) fitting windows or fits a user-specified `[t_min, t_max]` lag range and converts all GROMACS outputs directly to SI units ($\mathrm{m^2/s}$, $\mathrm{S/m}$, and $\mathrm{mPa\cdot s}$):

```bash
python3 postprocess_ordern.py example_gromacs_output --temp 298.15
```
