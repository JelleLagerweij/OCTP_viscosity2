# OCTP: On-the-Fly Order-$n$ Transport & Correlation Sampling in GROMACS

On-the-fly Equilibrium Molecular Dynamics (EMD) calculation of transport properties and general multi-$\tau$ vector correlations in GROMACS using the Einstein–Helfand relations and a decoupled Order-$n$ sampler. If this module is used, please cite:

> Jamali SH, Wolff L, Becker TM, de Groen M, Ramdin M, Hartkamp R, Bardow A, Vlugt TJH, Moultos OA. OCTP: A Tool for On-the-Fly Calculation of Transport Properties of Fluids with the Order-n Algorithm in LAMMPS. *J. Chem. Inf. Model.* 2019, 59 (4), 1290–1294 (DOI: 10.1021/acs.jcim.8b00939).

## Architecture

The GROMACS implementation in `OCTP/gromacs/src/` separates the hierarchical correlator from the physical observables so new properties can be added without modifying the correlation engine or `mdrun` integration hooks:

1. **`octp::OrderNSampler`** (`ordern_sampler.h` / `ordern_sampler.cpp`): Standalone C++17 multi-block correlator with zero GROMACS dependencies. Supports:
   - `AutoMSD`: exact OCTP decimation for $\langle [X_k(t+\tau) - X_k(t)]^2 \rangle$ (with optional linear drift $\langle X_k(t+\tau) - X_k(t) \rangle$ for mean-subtracted bulk viscosity).
   - `SymmetricCrossMSD`: upper-triangular cross-MSDs $\langle \Delta \mathbf{X}_a(\tau) \cdot \Delta \mathbf{X}_b(\tau) \rangle$ across vector sets.
   - `DirectCorrelation`: Ramírez block-averaged time correlations $\langle \mathbf{Y}_a(t+\tau) \cdot \mathbf{Y}_b(t) \rangle$ plus exact zero-lag means and covariances (designed for colleagues adding fluctuation/relaxation properties such as Bulk/Young's modulus box-strain correlations).
   - Optional composite Simpson 1/3 pre-integration and rank-portable `.cpt` checkpoint serialization.
2. **`octp::IOrderNObservable`** (`ordern_observable.h`): Lightweight interface declaring sampling/output cadences, step-workload flags (`needsVirial()`, `needsHostCoordinates()`, `needsMoleculeTracker()`, `needsMolecularDipoles()`), `sample()`, `writeOutput()`, and checkpoint hooks.
3. **`octp::MoleculeTracker`** (`molecule_tracker.h` / `molecule_tracker.cpp`): Groups `.tpr` `molblock`s by `moltype`, reconstructs whole molecules across periodic boundaries (including virtual sites and DD-split macromolecules), shards molecules across PP ranks via `MPI_Reduce_scatter`, unwraps molecular COMs incrementally using the live triclinic `box(t)` (avoiding GROMACS's post-hoc $NPT$ unwrapping error), and tracks barycentric system COM drift and intramolecular dipoles.
4. **Built-in Transport Observables** (`observables_transport.h` / `observables_transport.cpp`):
   - `DiffusivityObservable` (`ordern-diffusivity = yes` $\rightarrow$ `selfdiffusivity.dat`)
   - `OnsagerObservable` (`ordern-onsager = yes` $\rightarrow$ `onsagercoefficient.dat`)
   - `ElectricalConductivityObservable` (`ordern-elec-cond = yes` $\rightarrow$ `electricalconductivity.dat`)
   - `ViscosityObservable` (`ordern-viscosity = yes` $\rightarrow$ `viscosity.dat`, shear `MSD_off` / `MSD_all` / Franco & Firoozabadi `MSD_all2` + mean-subtracted `MSD_bulkvisc`)
5. **`gmx::OrderNModuleInfo`** (`ordern_mdmodule.h` / `ordern_mdmodule.cpp`): Native GROMACS `IMDModule` providing `.mdp` parsing in `gmx grompp`, `.tpr` persistence, `.cpt` checkpoint restarts, and step-synchronized CPU/GPU sampling in `gmx mdrun`.

> **Note on EMD Thermal Conductivity & Soret in GROMACS:** Because GROMACS accumulates only global 3×3 shift-force virials rather than per-atom centroid virials for SHAKE/LINCS constraints, settles, and SPME, Green–Kubo / Einstein–Helfand heat-flux observables are intentionally omitted in GROMACS (use Müller-Plathe / RNEMD for thermal conductivity and thermodiffusion in GROMACS).

## Building GROMACS with OCTP

From the repository root:

```bash
./OCTP/gromacs/build_cpu.sh      # Sync OCTP into gromacs/ and build CPU gmx -> gromacs/build-cpu/bin/gmx
./OCTP/gromacs/build_gpu.sh      # Sync OCTP into gromacs/ and build GPU gmx -> gromacs/build-gpu/bin/gmx
```

Both scripts run `OCTP/gromacs/octp_sync.sh`, which copies changed files from `OCTP/gromacs/src/` into `gromacs/src/gromacs/applied_forces/ordern/` and idempotently hooks the four upstream GROMACS registration/loop files (backed up as `*.octp_orig` and tracked in `gromacs/.octp_synced`). Run `./OCTP/gromacs/octp_sync.sh --unsync` to restore `gromacs/` to untouched upstream state.

## `.mdp` Options Quick Reference

The module requires a **constant box volume (NVE or NVT, any thermostat)**: mdrun stops with an error as soon as the box volume changes (`pcoupl` other than `no`, or `deform`). Equilibrate the density in a preceding NPT run.

```ini
; OCTP on-the-fly Order-n transport properties
ordern-diffusivity       = yes
ordern-onsager           = yes
ordern-elec-cond         = yes
ordern-viscosity         = yes
ordern-dxyz              = no
ordern-nb                = 15
ordern-nbe               = 20
ordern-nstpos            = 100
ordern-nstvisc           = 2
ordern-nstout            = 10000
ordern-diff-file         = selfdiffusivity.dat
ordern-onsager-file      = onsagercoefficient.dat
ordern-elec-file         = electricalconductivity.dat
ordern-visc-file         = viscosity.dat
ordern-format            = %g
```

See Sphinx documentation pages in [doc/ordern.rst](doc/ordern.rst) and [doc/mdp-options-ordern.rst](doc/mdp-options-ordern.rst) (automatically synced into `gromacs/docs/` by `octp_sync.sh`) for full equations, unit conversions, GPU execution behavior, and adding custom `IOrderNObservable` properties (such as Bulk and Young's modulus box-vector correlations). Example input decks and Python postprocessing scripts are provided in [examples/Basic inputs/](examples/Basic%20inputs/) and [examples/Complete example with postprocessing in python/](examples/Complete%20example%20with%20postprocessing%20in%20python/).

## License

Distributed under the GNU Lesser General Public License, version 2.1 (LGPL-2.1); see [LICENSE](../../LICENSE).
