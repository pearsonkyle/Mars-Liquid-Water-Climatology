"""How much ice under dry soil raises the thermal inertia an orbiter would measure.

THEMIS thermal inertia (the ASU 100 m mosaic, Fergason et al. 2006) is derived from night-time
temperatures as if the ground were uniform. Ice-cemented ground beneath a dry layer conducts the
stored heat back up at night, so the night is warmer and the inferred ("apparent") inertia is higher
than the dry layer's (Mellon & Jakosky 1993; Putzig & Mellon 2007; Bandfield 2007).

This script runs the thermal model (marsclimate.thermal) for
  * uniform ground over a range of inertias, which maps a night temperature to an inertia, and
  * dry ground of the sites' median inertia over ice-cemented ground (TI 2000) at a set of depths,
and converts each layered night (4 AM local time by default, about THEMIS's night pass) into an
apparent inertia per sol. The result is the calibration for a relative test: if brain terrain held
ice nearer the surface than the ground around it, its apparent inertia would be higher by about this
much (scripts/terrain_thermal.py measures the inside-minus-around difference).

Usage:
  python scripts/ice_signature.py --lat 40 --albedo 0.245 --dry-ti 198 --out data/results/ice_signature.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

from marsclimate.orbit import SOL_SECONDS, Orbit
from marsclimate.thermal import RHOC_DRY, Column, run_model

DEPTHS = np.array([0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0])
TI_GRID = np.geomspace(40, 3000, 40)


def night_temperatures(lat: float, albedo: float, ti_values: np.ndarray, ice_depths: np.ndarray, dry_ti: float,
                       local_hour: float = 4.0, years: int = 3, steps_per_sol: int = 48,
                       obliquity: float = 25.19, ls_perihelion: float = 251.0) -> dict:
    """Surface temperature at local_hour on every sol, for uniform ground (one column per inertia) and for
    dry ground over ice at each depth. ``usable`` marks sols where no column is held at the CO2 frost point."""
    if not -90 <= lat <= 90:
        raise ValueError("latitude must be within [-90, 90]")
    if not 0 <= albedo <= 1 or dry_ti <= 0 or np.any(np.asarray(ti_values) <= 0):
        raise ValueError("albedo must be 0-1 and inertias positive")
    if np.any(np.asarray(ice_depths) < 0):
        raise ValueError("ice depths must be zero or positive")
    if not 0 <= local_hour < 24:
        raise ValueError("local hour must be 0-24")
    orbit = Orbit(obliquity=obliquity, ls_perihelion=ls_perihelion)
    nt, nd = len(ti_values), len(ice_depths)
    col = Column(latitude_deg=np.full(nt + nd, lat), albedo=albedo,
                 thermal_inertia=np.concatenate([ti_values, np.full(nd, dry_ti)]),
                 ice_depth=np.concatenate([np.full(nt, np.nan), ice_depths]))
    res = run_model(orbit, col, years=years, steps_per_sol=steps_per_sol, record_surface=True)
    s = res.surface_series
    n_sols = s.shape[0] // steps_per_sol
    step = int(round(local_hour / 24 * steps_per_sol))
    idx = np.arange(n_sols) * steps_per_sol + step
    t = s[idx]
    sec = idx * (SOL_SECONDS / steps_per_sol)
    ls = orbit.ls_at(sec)
    usable = np.all(t > col.t_co2 + 0.5, axis=1)
    return {"ls": ls, "t_hom": t[:, :nt], "t_layer": t[:, nt:], "usable": usable}


def two_layer_inertia(dry_ti: float, ice_ti: float, depths: np.ndarray, period: float = SOL_SECONDS) -> np.ndarray:
    """|effective inertia| of dry ground over ice at each depth for a sinusoidal wave (analytic, linear)."""
    kappa = (dry_ti / RHOC_DRY) ** 2
    skin = np.sqrt(2 * kappa / (2 * np.pi / period))
    refl = (ice_ti - dry_ti) / (ice_ti + dry_ti)
    x = refl * np.exp(-2 * (1 + 1j) * np.asarray(depths, float) / skin)
    return np.abs(dry_ti * (1 + x) / (1 - x))


def apparent_ti(t_hom: np.ndarray, ti_values: np.ndarray, t_obs: np.ndarray) -> np.ndarray:
    """Inertia of the uniform ground that is as warm as t_obs on the same sol (log-interpolated; NaN outside).

    Above roughly TI 2000 the pre-dawn temperature stops rising (the night approaches the diurnal mean),
    so each sol's curve is used up to its warmest point only."""
    out = np.full(t_obs.shape, np.nan)
    logti = np.log(ti_values)
    for k in range(t_obs.size):
        top = int(np.argmax(t_hom[k])) + 1
        curve = t_hom[k, :top]
        if top >= 2 and np.all(np.diff(curve) > 0) and curve[0] <= t_obs[k] <= curve[-1]:
            out[k] = np.exp(np.interp(t_obs[k], curve, logti[:top]))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lat", type=float, default=40.0)
    ap.add_argument("--albedo", type=float, default=0.245)
    ap.add_argument("--dry-ti", type=float, default=198.0)
    ap.add_argument("--hour", type=float, default=4.0, help="local time of the night observation")
    ap.add_argument("--out", type=Path, default=Path("data/results/ice_signature.json"))
    args = ap.parse_args()
    try:
        r = night_temperatures(args.lat, args.albedo, TI_GRID, DEPTHS, args.dry_ti, local_hour=args.hour)
    except ValueError as err:
        raise SystemExit(str(err)) from err
    out = {"lat": args.lat, "albedo": args.albedo, "dry_ti": args.dry_ti, "ice_ti": 2000.0, "local_hour": args.hour,
           "sols_used": int(r["usable"].sum()), "depths": []}
    for k, z in enumerate(DEPTHS):
        app = apparent_ti(r["t_hom"], TI_GRID, r["t_layer"][:, k])[r["usable"]]
        app = app[np.isfinite(app)]
        p5, p50, p95 = np.percentile(app, [5, 50, 95])
        out["depths"].append({"ice_depth_m": float(z), "apparent_ti_median": round(float(p50), 1),
                              "apparent_ti_5": round(float(p5), 1), "apparent_ti_95": round(float(p95), 1),
                              "excess_median": round(float(p50 - args.dry_ti), 1),
                              "analytic_two_layer": round(float(two_layer_inertia(args.dry_ti, 2000.0, [z])[0]), 1)})
        print(f"ice at {z:5.2f} m: apparent TI {p50:6.0f} (5-95% over the year {p5:.0f}-{p95:.0f})")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=1))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    sys.exit(main())
