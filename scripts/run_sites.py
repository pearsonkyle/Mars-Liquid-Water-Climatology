"""Run the ice-table and freeze-thaw model at named sites with their own surface properties.

Each site has its own latitude, albedo, thermal inertia and elevation (for example the brain terrain
images, with TES albedo, THEMIS or TES thermal inertia and MOLA elevation). For every obliquity and
perihelion case the script does what the grid does (scripts/run_freeze_thaw.py), one column per site:

1. a dry column: the equilibrium ice-table depth, with the atmosphere's vapour scaled by the site's
   surface pressure (marsclimate.elevation, as scripts/run_ice_elevation.py);
2. ice placed 2 cm down: warming crossings of 250 K and 273 K a year, and the ice's peak temperature.

Crossings count only where the equilibrium ice table is within 1 m, as in the band totals.

Input CSV columns: name, lat, lon, albedo, thermal_inertia, elevation_m.
Usage:
  python scripts/run_sites.py data/sites/brain_terrain_sites.csv --out data/results/sites.csv
"""
from __future__ import annotations

import argparse
import csv
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from marsclimate.elevation import surface_pressure  # noqa: E402
from marsclimate.history import MIN_CYCLES_PER_YEAR, SHALLOW_ICE_M  # noqa: E402
from marsclimate.ice import (  # noqa: E402
    R_VAPOR,
    atmospheric_vapor_pressure,
    equilibrium_ice_depth,
    water_column_for_obliquity,
)
from marsclimate.orbit import Orbit  # noqa: E402
from marsclimate.thermal import Column, run_model  # noqa: E402

BURIED_DEPTH_M = 0.02
THRESHOLDS = (273.0, 250.0)
#: Accepted input ranges (outside them the run stops with a message).
RANGES = {
    "lat": (-90.0, 90.0),
    "albedo": (0.0, 1.0),
    "thermal_inertia": (20.0, 3000.0),
    "elevation_m": (-9000.0, 22000.0),
}
OUT_COLUMNS = ["name", "lat", "lon", "albedo", "thermal_inertia", "elevation_m", "obliquity", "ls_perihelion",
               "surface_mean_K", "surface_max_K", "ice_table_m", "ice_2cm_max_K", "cycles_250", "cycles_273"]


@dataclass(frozen=True)
class Sites:
    name: list[str]
    lat: np.ndarray
    lon: np.ndarray
    albedo: np.ndarray
    thermal_inertia: np.ndarray
    elevation_m: np.ndarray


def read_sites(path: Path) -> Sites:
    """Read and check a site table; stop with a clear message on a missing column or a value out of range."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise SystemExit(f"{path}: no sites")
    need = ["name", "lat", "lon", *[k for k in RANGES if k != "lat"]]
    missing = [k for k in need if k not in rows[0]]
    if missing:
        raise SystemExit(f"{path}: missing columns {missing}")
    cols: dict[str, np.ndarray] = {}
    for key in ("lat", "lon", "albedo", "thermal_inertia", "elevation_m"):
        try:
            cols[key] = np.array([float(r[key]) for r in rows])
        except ValueError as err:
            raise SystemExit(f"{path}: column {key} must be numeric ({err})") from err
        if not np.all(np.isfinite(cols[key])):
            raise SystemExit(f"{path}: column {key} has empty or non-finite values")
        if key in RANGES:
            lo, hi = RANGES[key]
            bad = (cols[key] < lo) | (cols[key] > hi)
            if bad.any():
                first = [rows[i]["name"] for i in np.nonzero(bad)[0][:3]]
                raise SystemExit(f"{path}: {key} must be within [{lo}, {hi}]; out of range at {first}")
    return Sites([r["name"] for r in rows], cols["lat"], cols["lon"], cols["albedo"],
                 cols["thermal_inertia"], cols["elevation_m"])


def run_sites(sites: Sites, obliquity: float, ls_perihelion: float, eccentricity: float = 0.0934,
              years: int = 4, steps: int = 48) -> dict[str, np.ndarray]:
    """Ice table, 2-cm ice temperature and freeze-thaw crossings at every site for one orbit."""
    if not 0.0 <= obliquity <= 90.0:
        raise SystemExit("obliquity must be within [0, 90] degrees")
    orbit = Orbit(obliquity=obliquity, eccentricity=eccentricity, ls_perihelion=ls_perihelion)
    surface = {"latitude_deg": sites.lat, "albedo": sites.albedo, "thermal_inertia": sites.thermal_inertia}
    dry = run_model(orbit, Column(**surface), years=years, steps_per_sol=steps)
    p_v = atmospheric_vapor_pressure(water_column_for_obliquity(obliquity))
    scale = surface_pressure(sites.elevation_m) / surface_pressure(0.0)
    rho_atm = p_v * scale / (R_VAPOR * dry.surface_mean)
    z_eq = np.array([equilibrium_ice_depth(dry.depth, dry.rho_sat_mean[:, j], rho_atm[j])
                     for j in range(sites.lat.size)])
    ice = np.full(sites.lat.shape, BURIED_DEPTH_M)
    wet = run_model(orbit, Column(**surface, ice_depth=ice), years=years, steps_per_sol=steps,
                    probe_depth=ice, thresholds=THRESHOLDS)
    shallow = np.nan_to_num(z_eq, nan=np.inf) <= SHALLOW_ICE_M
    cycles = np.where(shallow[None, :], wet.probe["cycles"], 0.0)
    cycles = np.where(cycles >= MIN_CYCLES_PER_YEAR, cycles, 0.0)
    return {
        "surface_mean_K": dry.surface_mean,
        "surface_max_K": dry.surface_max,
        "ice_table_m": z_eq,
        "ice_2cm_max_K": wet.probe["daily_max"].max(axis=0),
        "cycles_273": cycles[0],
        "cycles_250": cycles[1],
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sites", type=Path, help="CSV: name, lat, lon, albedo, thermal_inertia, elevation_m")
    ap.add_argument("--out", type=Path, default=Path("data/results/sites.csv"))
    ap.add_argument("--obliquities", type=float, nargs="+", default=[25.19, 30, 35, 40])
    ap.add_argument("--perihelia", type=float, nargs="+", default=[251.0, 71.0])
    ap.add_argument("--eccentricity", type=float, default=0.0934)
    ap.add_argument("--years", type=int, default=4)
    ap.add_argument("--steps", type=int, default=48)
    args = ap.parse_args()
    if not 1 <= args.years <= 20 or not 12 <= args.steps <= 480:
        ap.error("--years must be 1-20 and --steps 12-480")
    if not 0 <= args.eccentricity < 0.2:
        ap.error("--eccentricity must be within [0, 0.2)")
    sites = read_sites(args.sites)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(OUT_COLUMNS)
        for obl in args.obliquities:
            for lsp in args.perihelia:
                res = run_sites(sites, obl, lsp, args.eccentricity, args.years, args.steps)
                for j, name in enumerate(sites.name):
                    w.writerow([name, sites.lat[j], sites.lon[j], sites.albedo[j], sites.thermal_inertia[j],
                                sites.elevation_m[j], obl, lsp, *(f"{res[k][j]:.4g}" for k in OUT_COLUMNS[8:])])
                print(f"obliquity {obl:5.2f}  Ls_p {lsp:5.1f}  done", flush=True)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
