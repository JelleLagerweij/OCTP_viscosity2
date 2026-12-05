### Postprocessing GROMACS OCTP Order-$n$ Output in Python

The `.dat` files written by GROMACS (`selfdiffusivity.dat`, `onsagercoefficient.dat`, `electricalconductivity.dat`, `viscosity.dat`) follow the same `#Time` and `MSD__*` column layout as the LAMMPS OCTP package (`pip install octp-pp`, https://pypi.org/project/octp-pp/).

The `octp-pp` package (OCTP 2.0 branch, `OCTP/octp-pp` submodule) reads these files directly: it takes the units, species molecule counts and box volume from the file headers and the temperature, pressure and energies from the `gmx energy` output `<ensemble>_prod.xvg` (written by `examples/Basic inputs/run.sh`):

```python
import octp_pp as octp

pp = octp.PP_OCTP(".", ["run_1"], groups=["SOL", "NA", "CL"])   # run_1/ holds the output
pp.self_diffusivity(); pp.onsager_coeff(); pp.viscosity()
pp.electrical_conductivity()                                   # from electricalconductivity.dat
pp.electrical_conductivity_from_onsager(ion_names=["NA", "CL"], ion_charges=[1, -1])
pp.store()                                                      # SI units (output_units="si")
```

A self-contained Python postprocessing script is also provided in [postprocess_ordern.py](postprocess_ordern.py), which automatically identifies diffusive (`log-log` slope $\approx 1$) fitting windows or fits a user-specified `[t_min, t_max]` lag range and converts all GROMACS outputs directly to SI units ($\mathrm{m^2/s}$, $\mathrm{S/m}$, and $\mathrm{mPa\cdot s}$):

```bash
python3 postprocess_ordern.py example_gromacs_output --temp 298.15
```
