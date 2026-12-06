# OCTP: On-the-Fly Calculation of Transport Properties (LAMMPS & GROMACS)

Multi-engine repository for on-the-fly Equilibrium Molecular Dynamics (EMD) transport properties using the Einstein–Helfand relations and the hierarchical Order-$n$ algorithm.

## Repository Structure

```text
.
├── OCTP/
│   ├── lammps/    # LAMMPS OCTP fixes, computes, docs, examples, and build scripts
│   └── gromacs/   # GROMACS decoupled Order-n sampler, observables, docs, and build scripts
├── lammps/        # Upstream LAMMPS host source tree (git-stripped, ignored by Git)
└── gromacs/       # Upstream GROMACS host source tree (git-stripped, ignored by Git)
```

Both `/lammps/` and `/gromacs/` are listed in `.gitignore` and stripped of upstream `.git` metadata so host engine trees never conflict with OCTP commits.

## Quick Start

### LAMMPS (`OCTP/lammps/`)

See [OCTP/lammps/README.md](OCTP/lammps/README.md) and Sphinx manual pages in [OCTP/lammps/doc/](OCTP/lammps/doc/).

```bash
./OCTP/lammps/build_minimal.sh   # Bare LAMMPS + OCTP (no optional packages)
./OCTP/lammps/build_simple.sh    # Debug MPI build with standard packages -> lammps/build-simple/lmp
./OCTP/lammps/build_full.sh      # Release MPI+OMP+FFTW3+KOKKOS/INTEL build -> lammps/build-full/lmp
```

### GROMACS (`OCTP/gromacs/`)

See [OCTP/gromacs/README.md](OCTP/gromacs/README.md) and documentation in [OCTP/gromacs/doc/](OCTP/gromacs/doc/).

```bash
./OCTP/gromacs/build_cpu.sh      # Sync OCTP into gromacs/ and build CPU MPI/OpenMP gmx
./OCTP/gromacs/build_gpu.sh      # Sync OCTP into gromacs/ and build GPU-enabled gmx
```

## Citation

> Jamali SH, Wolff L, Becker TM, de Groen M, Ramdin M, Hartkamp R, Bardow A, Vlugt TJH, Moultos OA. OCTP: A Tool for On-the-Fly Calculation of Transport Properties of Fluids with the Order-n Algorithm in LAMMPS. *J. Chem. Inf. Model.* 2019, 59 (4), 1290–1294 (DOI: 10.1021/acs.jcim.8b00939).

## Development

```bash
git clone --recurse-submodules git@github.com:JelleLagerweij/OCTP_viscosity2.git   # includes OCTP/octp-pp
python3 -m venv .venv && source .venv/bin/activate      # or `direnv allow` (uses .envrc)
pip install maturin nbstripout pytest && (cd OCTP/octp-pp && maturin develop --release)
nbstripout --install --attributes .gitattributes        # once per clone: strip notebook outputs on commit
```

Notebooks are committed without outputs (`.gitattributes` + nbstripout); they regenerate their results from
the example data.

## License

OCTP is distributed under the GNU Lesser General Public License, version 2.1 (LGPL-2.1); see [LICENSE](LICENSE). The `octp-pp` post-processing package (`OCTP/octp-pp`, git submodule) has its own license (MIT).
