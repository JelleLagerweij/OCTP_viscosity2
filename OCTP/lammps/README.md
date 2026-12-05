# OCTP: On-the-Fly Calculation of Transport Properties in LAMMPS

On-the-fly calculation of transport properties of pure fluids, mixtures, and electrolytes using the Einstein–Helfand relations and the order-n algorithm in Equilibrium Molecular Dynamics (EMD). If this package is used, please cite:

> Jamali SH, Wolff L, Becker TM, de Groen M, Ramdin M, Hartkamp R, Bardow A, Vlugt TJH, Moultos OA. OCTP: A Tool for On-the-Fly Calculation of Transport Properties of Fluids with the Order-n Algorithm in LAMMPS. *J. Chem. Inf. Model.* 2019, 59 (4), 1290–1294 (DOI: 10.1021/acs.jcim.8b00939).

## Overview

The `ordern/*` fix family shares a common 64-bit order-n multi-block correlator (`FixOrderN`, based on Dubbeldam et al., *Mol. Simul.* 2009, 35, 1084–1097) using 15 logarithmic blocks of 20 lag elements ($20^{15} > 2^{63} - 1$, spanning the full 64-bit LAMMPS timestep range automatically, with duplicate block-boundary lag times omitted on output so `Time` is strictly increasing) to sample mean-squared displacements (MSDs) and cross-correlations on the fly:

- `ordern/diffusivity`: self-diffusion MSDs from molecule centers of mass via `compute chunk/atom`, sharded across MPI ranks.
- `ordern/onsager`: multicomponent Onsager MSDs (all self-species and cross-species pairs) from species centers of mass via `compute chunk/atom`.
- `ordern/viscosity`: shear and bulk viscosity MSDs from the system pressure tensor (`compute pressure`), integrated via Simpson's rule.
- `ordern/thermal/conductivity`: thermal conductivity MSDs from the system heat flux (`compute heat/flux`), integrated via Simpson's rule.
- `ordern/soret`: thermodiffusion (Soret and Dufour) cross-MSDs between the Simpson-integrated heat flux (`compute heat/flux`) and unwrapped species centers of mass (`compute chunk/atom`).
- `ordern/electrical/conductivity`: electrical conductivity MSDs from the unwrapped translational/point dipole moment vector (`compute dipole/charge`, `compute dipole`, or `compute dipole/tip4p`).

OCTP also provides two auxiliary computes:
- `compute centroid/stress/kspace/atom`: evaluates the **full 9-component asymmetric centroid atomic stress** (Surblys et al., *Phys. Rev. E* 2019, *J. Appl. Phys.* 2021; Boone et al., *J. Chem. Theory Comput.* 2019) for molecular bonded/constraint (`bond`, `angle`, `dihedral`, `improper`, `fix shake`, `fix rigid/small`) and short-range `pair` interactions while adding the **standard non-centroid per-atom virial** (`compute stress/atom`) for long-range `kspace` (PPPM/Ewald) electrostatics, so `compute heat/flux` works directly on polar and ionic molecular fluids.
- `compute dipole/charge`: evaluates the unwrapped 3-component dipole vector while optionally overriding fixed charges per atom type (without modifying simulation charges or forces), skipping zero-charge atoms before coordinate unwrapping, and toggling dynamic polarizability/fluctuating-charge support.

> **Important warning on KSpace (PPPM/Ewald) heat flux:** `compute centroid/stress/kspace/atom` computes the full centroid stress form for molecular and short-range interactions, **NOT** for the reciprocal-space PPPM/Ewald (`kspace`) contribution, which uses LAMMPS's standard non-centroid per-atom KSpace virial (Sirk et al., *J. Chem. Phys.* 2013). Whenever a `kspace_style` is active, both a LAMMPS log warning and an explicit `#WARNING:` header line in `thermconductivity.dat` / `soret.dat` are written. Non-bonded many-body `pair` potentials (e.g., Tersoff, SW, AIREBO, ReaxFF, ML potentials) remain unsupported.

## Syntax

```lammps
fix ID group-ID ordern/diffusivity             Nevery Nfreq c_chunk1 [c_chunk2 ...] [keyword value ...]
fix ID group-ID ordern/onsager                 Nevery Nfreq c_chunk1 [c_chunk2 ...] [keyword value ...]
fix ID group-ID ordern/viscosity               Nevery Nfreq c_pres                  [keyword value ...]
fix ID group-ID ordern/thermal/conductivity    Nevery Nfreq c_flux                  [keyword value ...]
fix ID group-ID ordern/soret                   Nevery Nfreq c_flux c_chunk1 [...]   [keyword value ...]
fix ID group-ID ordern/electrical/conductivity Nevery Nfreq c_dipole                [keyword value ...]

compute ID group-ID centroid/stress/kspace/atom temp-ID [ke|pair|bond|angle|dihedral|improper|kspace|fix|virial ...]
compute ID group-ID dipole/charge [charges q1 q2 ... qN] [dynamic yes|no]
```

- `Nevery` = sampling interval in timesteps. For `ordern/viscosity`, `ordern/thermal/conductivity`, and `ordern/soret`, Simpson's rule evaluates correlations every `2 * Nevery` steps, so `Nfreq` must be a multiple of `2 * Nevery`; for the remaining three styles, `Nfreq` must be a multiple of `Nevery`.
- `Nfreq` = output file write interval in timesteps.
- Compute inputs:
  - `ordern/diffusivity` and `ordern/onsager`: one `compute chunk/atom` ID per chemical species (disjoint species; `ordern/onsager` requires equal-mass molecules within each species chunk). Using `molecule compress yes nchunk once ids once` is recommended.
  - `ordern/viscosity`: one 6-component `compute pressure` ID.
  - `ordern/thermal/conductivity`: one 6-component `compute heat/flux` ID.
  - `ordern/soret`: one 6-component `compute heat/flux` ID followed by one `compute chunk/atom` ID per chemical species (disjoint species, equal-mass molecules within each species chunk).
  - `ordern/electrical/conductivity`: one 3-component dipole vector compute ID (`compute dipole/charge`, `compute dipole`, or `compute dipole/tip4p`).
- `compute dipole/charge` options:
  - `charges q1 q2 ... qN`: specify custom charges for all `N` atom types (`1..N`) used *only* by this compute (leaving MD forces, energies, and `atom->q` untouched). Atom types set to `0` (e.g., neutral solvent `Ow` and `Hw` sites) are skipped before coordinate unwrapping. Defaults `dynamic` to `no` unless explicitly overridden.
  - `dynamic yes|no`: when `yes` (default if `charges` is omitted), evaluates live per-atom `atom->q`, point dipoles (`atom->mu`), and per-step net-charge checks for polarizable or fluctuating-charge models. When `no` (default if `charges` is specified), uses fixed charges only, checks net charge once at initialization, and skips `0`-charge atoms in a minimal inner loop.

### Optional Keywords for `fix ordern/*`

| Keyword | Values | Default | Description |
| --- | --- | --- | --- |
| `file` | `filename` | style-dependent (`selfdiffusivity.dat`, `onsagercoefficient.dat`, `viscosity.dat`, `thermconductivity.dat`, `soret.dat`, `electricalconductivity.dat`) | Output filename |
| `start` | timestep $\ge 0$ | `0` | Timestep to begin sampling (multiple of `Nevery`, or `2 * Nevery` for Simpson styles) |
| `format` | C printf format | `%g` | Numeric output format |
| `title` | string | none | Custom `#TITLE:` header line |
| `Dxyz` | `yes` \| `no` | `no` | Also write `x`, `y`, `z` MSD components (`ordern/diffusivity`, `ordern/onsager`, and `ordern/soret` only) |
| `TCconvective` | `yes` \| `no` | `no` | Also write convective heat-flux MSD components (`ordern/thermal/conductivity` and `ordern/soret` only) |

## Example Input Snippet

```lammps
# Ensure contiguous molecule IDs (use single yes when monoatomic ions/atoms are present)
reset_atoms mol all single yes

group wat type 3 5
group met type 1 2 4

compute cw wat chunk/atom molecule compress yes nchunk once ids once
compute cm met chunk/atom molecule compress yes nchunk once ids once

fix f_self all ordern/diffusivity 1000 100000 c_cw c_cm file diffself.dat
fix f_ons  all ordern/onsager     1000 100000 c_cw c_cm file diffonsag.dat

compute T all temp
compute P all pressure T
fix f_visc all ordern/viscosity 5 100000 c_P file viscosity.dat

compute KE all ke/atom
compute PE all pe/atom
compute ST all centroid/stress/kspace/atom NULL virial
compute heatflux all heat/flux KE PE ST
fix f_cond  all ordern/thermal/conductivity 5 100000 c_heatflux file tconductivity.dat
fix f_soret all ordern/soret                5 100000 c_heatflux c_cw c_cm file soret.dat

compute dip all dipole/charge
# Optional for scaled-charge electrolytes (e.g., types: 1=Ow, 2=Hw, 3=Na+, 4=Cl-):
# ignore water (0.0) and assign full formal ion charges (+1.0, -1.0) without altering MD forces:
# compute dip all dipole/charge charges 0.0 0.0 1.0 -1.0 dynamic no
fix f_elec all ordern/electrical/conductivity 100 100000 c_dip file econductivity.dat
```

## Output Normalization

All `ordern/*` fixes require a **constant box volume (NVE or NVT ensemble, any thermostat)**: LAMMPS stops with an error if a fix changes the box size during the run (`fix npt/nph/press/berendsen/deform/box/relax`, shrink-wrapped boundaries) or if the volume changed between runs (`change_box`). Equilibrate the density in a preceding NPT run.

Output files use the same machine-readable header layout as the OCTP GROMACS module: an optional `#TITLE:` line, metadata lines (`#OCTP_VERSION: 2.0.0`, `#ENGINE: lammps`, `#PROPERTY:`, `#UNITS:`, `#TIME_UNIT:`, `#MSD_UNIT:`, `#MEAN_VOLUME_NM3:`, `#SPECIES_MOLECULES:`, `#MSD_DIVIDED_BY:`, `#MEAN_PRESSURE_BAR:`, `#ELEC_CHARGES:`; `#MEAN_VOLUME_SIGMA3:`/`#MEAN_PRESSURE_LJ:` for `units lj`), `#WARNING:`/`#NOTE:` lines with units and slope-to-SI conversion factors, then the `#Time` column header. Output is rewritten every `Nfreq` steps and flushed at the end of a run.

Each output file documents the remaining postprocessing divisor in its `#NOTE:` header:
- `ordern/diffusivity`: the slope is $D_i$ directly (MSDs are per molecule: already divided by $N_i$ and by $6$, or $2$ per axis; header `#MSD_DIVIDED_BY: N_i`).
- `ordern/onsager`: the slope is $\Lambda_{ij}$ directly (MSDs already divided by the total number of tracked molecules $N$ and by $6$, or $2$ per axis; header `#MSD_DIVIDED_BY: N_total`), with number-flux Onsager coefficients $L_{ij} = \frac{N}{V k_{\mathrm{B}}} \Lambda_{ij}$.
- `ordern/viscosity`: divide slope by $T$ (factors $2$ / $10$ and $V / k_{\mathrm{B}}$ are already applied).
- `ordern/thermal/conductivity`: slope gives $L_{qq}$ (factor $1 / (6 V k_{\mathrm{B}})$, or $1 / (2 V k_{\mathrm{B}})$ per axis, is already applied); divide by $T^2$ for pure-fluid $\lambda = L_{qq} / T^2$, or subtract the Dufour term $\sum_{i,j} L_{qi} (\mathbf{L}^{-1})_{ij} L_{jq}$ before dividing by $T^2$ in mixtures.
- `ordern/soret`: slope gives unprimed heat–mass Onsager coefficients $L_{iq}$ (factor $1 / (6 V k_{\mathrm{B}})$, or $1 / (2 V k_{\mathrm{B}})$ per axis, is already applied); subtract partial molecular enthalpies $\sum_j \bar{h}_j L_{ij}$ to obtain reduced $L_{iq}'$, heats of transport $Q_i^*$, and Soret coefficients $S_T$.
- `ordern/electrical/conductivity`: divide slope by $V k_{\mathrm{B}} T$ and convert `(charge * length)^2 / (time * V * k_B * T)` to S/m (factor $6$, or $2$ per axis, is already applied).

## Building LAMMPS with OCTP

Automatic CMake sync-and-build scripts are provided in `OCTP/lammps/` (expecting the LAMMPS source tree at `<repo>/lammps` or `$LAMMPS_DIR`):

```bash
./OCTP/lammps/build_minimal.sh   # Core LAMMPS + OCTP only (no optional packages)
./OCTP/lammps/build_simple.sh    # Debug/test build (-O0 -g3, MPI, KISS FFT, standard physics packages)
./OCTP/lammps/build_full.sh      # Production build (-O3, MPI + OpenMP, INTEL/KOKKOS/OPT, FFTW3, H5MD)
```

Each script runs `octp_sync.sh` first, syncing modified C++ sources from `OCTP/lammps/src/` (`*.cpp`/`*.h`) into `$LAMMPS_DIR/src/` and Sphinx manual pages from `OCTP/lammps/doc/` (`*.rst`) into `$LAMMPS_DIR/doc/src/` (tracked via `.octp_synced` in each destination directory without overwriting upstream LAMMPS files).

## Building LAMMPS Documentation with OCTP

Sphinx reStructuredText pages matching LAMMPS manual conventions are provided in `OCTP/lammps/doc/` (`fix_ordern.rst`, `compute_centroid_stress_kspace_atom.rst`, and `compute_dipole_charge.rst`), alongside the C++ sources in `OCTP/lammps/src/`. `octp_sync.sh` automatically syncs `doc/*.rst` into `$LAMMPS_DIR/doc/src/` (tracked via `$LAMMPS_DIR/doc/src/.octp_synced` without modifying any existing LAMMPS files), allowing LAMMPS's `make-globbed-tocs.py` step to include the OCTP fix and compute pages in both HTML (`cmake -D BUILD_DOC=on` or `make -C doc html`) and PDF (`make -C doc pdf`) documentation builds.

## License

Distributed under the GNU Lesser General Public License, version 2.1 (LGPL-2.1); see [LICENSE](../../LICENSE).
