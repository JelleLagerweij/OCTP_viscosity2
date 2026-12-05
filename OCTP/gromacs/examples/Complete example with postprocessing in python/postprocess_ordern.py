#!/usr/bin/env python3
"""Postprocess GROMACS OCTP Order-n .dat files into SI transport properties."""

from __future__ import annotations

import argparse
import math
import pathlib
import re

KB_SI = 1.380649e-23
E_CHARGE = 1.602176634e-19
ELEC_SI_FACTOR = (E_CHARGE * E_CHARGE * 1e21) / KB_SI


def load_ordern_table(path: pathlib.Path) -> tuple[list[str], dict[str, str], list[list[float]]]:
    meta: dict[str, str] = {}
    headers: list[str] = []
    rows: list[list[float]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            if line.startswith("#Time"):
                headers = line.lstrip("#").split()
            elif ":" in line:
                k, v = line.lstrip("#").split(":", 1)
                meta[k.strip()] = v.strip()
            continue
        rows.append([float(x) for x in line.split()])
    return headers, meta, rows


def parse_species_counts(meta: dict[str, str]) -> dict[str, int]:
    out: dict[str, int] = {}
    for tok in meta.get("SPECIES_MOLECULES", "").split():
        if "=" in tok:
            name, cnt = tok.split("=", 1)
            out[name] = int(cnt)
    return out


def fit_slope(
    rows: list[list[float]], col: int, t_min: float | None, t_max: float | None
) -> float:
    pts = [
        (r[0], r[col])
        for r in rows
        if r[0] > 0.0
        and math.isfinite(r[0])
        and math.isfinite(r[col])
        and (t_min is None or r[0] >= t_min)
        and (t_max is None or r[0] <= t_max)
    ]
    if len(pts) < 2:
        lo = max(0, len(rows) // 3)
        hi = max(lo + 2, (2 * len(rows)) // 3)
        pts = [(r[0], r[col]) for r in rows[lo:hi]]
    n = len(pts)
    mx = sum(p[0] for p in pts) / n
    my = sum(p[1] for p in pts) / n
    denom = sum((p[0] - mx) ** 2 for p in pts)
    return sum((p[0] - mx) * (p[1] - my) for p in pts) / denom if denom > 0.0 else 0.0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=pathlib.Path, help="Folder containing Order-n .dat files")
    ap.add_argument("--temp", type=float, default=298.15, help="Temperature in K (default: 298.15)")
    ap.add_argument("--tmin", type=float, default=None, help="Minimum lag time in ps")
    ap.add_argument("--tmax", type=float, default=None, help="Maximum lag time in ps")
    args = ap.parse_args()

    d = args.directory

    diff_file = d / "selfdiffusivity.dat"
    if diff_file.is_file():
        hdr, meta, rows = load_ordern_table(diff_file)
        counts = parse_species_counts(meta)
        print("Self-diffusivity:")
        for col_idx, name in enumerate(hdr[1:], start=1):
            m = re.match(r"MSD__(.+)$", name)
            if not m or name.endswith(("_x", "_y", "_z")):
                continue
            sp = m.group(1)
            n_i = counts.get(sp, 1)
            # files with "#MSD_DIVIDED_BY: N_i" are already per molecule
            div = 1 if meta.get("MSD_DIVIDED_BY") == "N_i" else n_i
            d_nm2_ps = fit_slope(rows, col_idx, args.tmin, args.tmax) / div
            print(f"  D({sp}) = {d_nm2_ps * 1e-6:.4e} m^2/s  ({d_nm2_ps:.4e} nm^2/ps, N={n_i})")

    ons_file = d / "onsagercoefficient.dat"
    if ons_file.is_file():
        hdr, meta, rows = load_ordern_table(ons_file)
        counts = parse_species_counts(meta)
        n_tot = max(1, sum(counts.values()))
        print("Onsager Lambda_ij:")
        for col_idx, name in enumerate(hdr[1:], start=1):
            if name.endswith(("_x", "_y", "_z")):
                continue
            pair = name.replace("MSD__", "")
            # files with "#MSD_DIVIDED_BY: N_total" are already divided by N_total
            div = 1 if meta.get("MSD_DIVIDED_BY") == "N_total" else n_tot
            lam_nm2_ps = fit_slope(rows, col_idx, args.tmin, args.tmax) / div
            print(f"  Lambda({pair}) = {lam_nm2_ps * 1e-6:.4e} m^2/s")

    elec_file = d / "electricalconductivity.dat"
    if elec_file.is_file():
        hdr, meta, rows = load_ordern_table(elec_file)
        vol_nm3 = float(meta["MEAN_VOLUME_NM3"].split()[0])
        slope = fit_slope(rows, hdr.index("MSD_all"), args.tmin, args.tmax)
        sigma = slope * ELEC_SI_FACTOR / (vol_nm3 * args.temp)
        print(f"Electrical conductivity:\n  sigma = {sigma:.4e} S/m  (<V> = {vol_nm3:.4f} nm^3)")

    visc_file = d / "viscosity.dat"
    if visc_file.is_file():
        hdr, _, rows = load_ordern_table(visc_file)
        eta_all2 = fit_slope(rows, hdr.index("MSD_all2"), args.tmin, args.tmax) / args.temp
        zeta = fit_slope(rows, hdr.index("MSD_bulkvisc"), args.tmin, args.tmax) / args.temp
        print(f"Viscosity:\n  eta (MSD_all2) = {eta_all2 * 1e3:.4f} mPa*s\n  zeta (bulk)    = {zeta * 1e3:.4f} mPa*s")


if __name__ == "__main__":
    main()
