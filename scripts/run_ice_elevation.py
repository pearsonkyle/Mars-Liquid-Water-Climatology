"""Equilibrium ice-table depth against latitude and elevation.

The thermal run does not depend on elevation, so one dry run per orbital case gives the
annual-mean saturation vapour density with depth. The ice table then follows from the
atmospheric vapour density, which scales with surface pressure (water vapour well mixed
near the surface): rho_atm(h) = rho_atm(0) * P(h) / P(0).

Usage: python scripts/run_ice_elevation.py --workers 4
"""
from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from marsclimate.elevation import surface_pressure  # noqa: E402
from marsclimate.ice import (  # noqa: E402
    DEFAULT_HUMIDITY,
    HUMIDITY_TABLES,
    R_VAPOR,
    atmospheric_vapor_pressure,
    equilibrium_ice_depth,
    water_column_for_obliquity,
)
from marsclimate.orbit import Orbit  # noqa: E402
from marsclimate.thermal import Column, run_model  # noqa: E402

OBLIQUITIES = [15, 17.5, 20, 22.5, 25.19, 27.5, 30, 32.5, 35, 37.5, 40, 42.5, 45]
ELEVATIONS_M = np.arange(-8000.0, 12001.0, 1000.0)


def ice_depth_from_profiles(depth: np.ndarray, rho_sat_mean: np.ndarray, surface_mean: np.ndarray,
                            obliquity: float, elevations: np.ndarray,
                            humidity: str = DEFAULT_HUMIDITY) -> np.ndarray:
    """Ice-table depth [m], shape (elevation, lat), from a dry column's annual-mean profiles (depth, lat)."""
    p_v0 = atmospheric_vapor_pressure(water_column_for_obliquity(obliquity, humidity))
    scale = surface_pressure(elevations) / surface_pressure(0.0)
    out = np.full((elevations.size, surface_mean.size), np.nan)
    for k, s in enumerate(scale):
        rho_atm = p_v0 * s / (R_VAPOR * surface_mean)
        out[k] = [equilibrium_ice_depth(depth, rho_sat_mean[:, j], rho_atm[j]) for j in range(surface_mean.size)]
    return out


def ice_depth_by_elevation(lat: np.ndarray, obliquity: float, ls_peri: float, eccentricity: float,
                           albedo: float, inertia: float, years: int, steps: int,
                           elevations: np.ndarray, humidity: str = DEFAULT_HUMIDITY) -> np.ndarray:
    """Ice-table depth [m], shape (elevation, lat); NaN where no ice is stable in the column."""
    orbit = Orbit(obliquity=obliquity, eccentricity=eccentricity, ls_perihelion=ls_peri)
    dry = run_model(orbit, Column(latitude_deg=lat, albedo=albedo, thermal_inertia=inertia),
                    years=years, steps_per_sol=steps)
    return ice_depth_from_profiles(dry.depth, dry.rho_sat_mean, dry.surface_mean, obliquity, elevations, humidity)


def from_grid(grid_path: Path, humidity: str) -> dict[str, np.ndarray]:
    """Recompute the elevation table from the dry profiles stored in a freeze-thaw grid (no model runs).

    The grid must hold ``dry_rho_sat_mean`` (scripts/run_freeze_thaw.py writes it) for the nominal surface.
    """
    with np.load(grid_path) as g:
        if "dry_rho_sat_mean" not in g.files:
            raise SystemExit(f"{grid_path} has no dry profiles; rebuild it with scripts/run_freeze_thaw.py")
        depth, rho, tmean = g["model_depth"], g["dry_rho_sat_mean"], g["dry_surface_mean"]
        obl, lsp, lat = g["obliquity"], g["ls_perihelion"], g["lat"]
        ecc, albedo, inertia = float(g["eccentricity"]), float(g["surface_albedo"][0]), float(g["surface_inertia"][0])
    z = np.array([[ice_depth_from_profiles(depth, rho[p, j], tmean[p, j], float(o), ELEVATIONS_M, humidity)
                   for j, o in enumerate(obl)] for p in range(lsp.size)])
    return {"z_ice": z, "lat": lat, "obliquity": obl, "ls_perihelion": lsp, "elevation": ELEVATIONS_M,
            "albedo": albedo, "inertia": inertia, "eccentricity": ecc, "humidity": np.array(humidity)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=Path("data/results/ice_table_elevation.npz"))
    ap.add_argument("--perihelia", type=float, nargs="+", default=[251.0, 71.0])
    ap.add_argument("--eccentricity", type=float, default=0.0934)
    ap.add_argument("--albedo", type=float, default=0.25)
    ap.add_argument("--inertia", type=float, default=250.0)
    ap.add_argument("--years", type=int, default=4)
    ap.add_argument("--steps", type=int, default=48)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--humidity", default=DEFAULT_HUMIDITY, choices=sorted(HUMIDITY_TABLES))
    ap.add_argument("--from-grid", type=Path, default=None,
                    help="reuse the dry profiles stored in this freeze_thaw_grid.npz instead of running the model")
    args = ap.parse_args()
    if args.from_grid is not None:
        out = from_grid(args.from_grid, args.humidity)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(args.out, **out)
        print("saved", args.out, "from", args.from_grid)
        return
    lat = np.arange(-89.0, 89.1, 1.0)
    cases = [(lp, o) for lp in args.perihelia for o in OBLIQUITIES]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futures = [pool.submit(ice_depth_by_elevation, lat, o, lp, args.eccentricity, args.albedo, args.inertia,
                               args.years, args.steps, ELEVATIONS_M, args.humidity) for lp, o in cases]
        results = []
        for (lp, o), f in zip(cases, futures, strict=True):
            results.append(f.result())
            print(f"Lp={lp:5.1f} obliquity={o:5.2f} done at {time.time() - t0:6.1f}s", flush=True)
    z = np.array(results).reshape(len(args.perihelia), len(OBLIQUITIES), ELEVATIONS_M.size, lat.size)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out, z_ice=z, lat=lat, obliquity=np.array(OBLIQUITIES, dtype=float),
                        ls_perihelion=np.array(args.perihelia), elevation=ELEVATIONS_M,
                        albedo=args.albedo, inertia=args.inertia, eccentricity=args.eccentricity,
                        humidity=np.array(args.humidity))
    print("saved", args.out)


if __name__ == "__main__":
    main()
