"""How deep the ground can freeze and thaw at the brain terrain latitudes.

Frost heave strong enough to build decametre cells would need a freezing front at roughly 9-15 m. This script
runs the 1D model to 40 m depth for the N band (33.7-45.4 N) and S band (29.8-49.1 S) and reports, per
obliquity case:

* the deepest point the annual maximum reaches 273 K and 250 K;
* the annual maximum temperature and annual swing (max minus mean) at 9, 12 and 15 m.

The ground below a few metres follows the annual-mean surface temperature, so the obliquity cycle (120 kyr) moves
it only by the change in that mean. The annual skin depth of ice-cemented ground is reported for reference.

Usage: python scripts/freezing_depth.py [--years 8] [--steps 24] [--ice-depth 0.2] [--bottom 40]
Writes data/results/freezing_depth.json (read by scripts/validate_model.py).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marsclimate.orbit import SOL_SECONDS, YEAR_SOLS, Orbit  # noqa: E402
from marsclimate.thermal import Column, make_grid, run_model  # noqa: E402

LATITUDES = [34.0, 40.0, 45.0, -30.0, -40.0, -49.0]
CASES = {  # name: (obliquity, Ls of perihelion, eccentricity)
    "today": (25.19, 251.0, 0.0934),
    "tilt35": (35.0, 251.0, 0.10),
    "tilt45_peN": (45.0, 71.0, 0.12),
    "tilt45_peS": (45.0, 251.0, 0.12),
}
REPORT_DEPTHS = (9.0, 12.0, 15.0)


def check_inputs(latitudes: list[float], obliquities: list[float], bottom: float) -> None:
    """Fail clearly on values outside the model's range."""
    if any(abs(v) > 90 for v in latitudes):
        raise ValueError("latitude must be within [-90, 90]")
    if any(not 0 <= v <= 60 for v in obliquities):
        raise ValueError("obliquity must be within [0, 60] degrees")
    if not 15.0 <= bottom <= 100.0:
        raise ValueError("bottom depth must be within 15-100 m to cover the 9-15 m frost-heave range")


def annual_skin_depth(thermal_inertia: float, rhoc: float) -> float:
    """sqrt(kappa P / pi) for one Mars year, metres."""
    kappa = thermal_inertia**2 / rhoc**2
    return float(np.sqrt(kappa * YEAR_SOLS * SOL_SECONDS / np.pi))


def deepest_crossing(depth: NDArray[np.float64], tmax: NDArray[np.float64], threshold: float) -> float:
    """Deepest depth whose annual maximum reaches ``threshold`` (linear between nodes); 0 if the surface does not."""
    above = tmax >= threshold
    if not above[0]:
        return 0.0
    if above.all():
        return float(depth[-1])
    i = int(np.flatnonzero(~above)[0])  # first node below threshold
    t0, t1 = tmax[i - 1], tmax[i]
    return float(depth[i - 1] + (t0 - threshold) / (t0 - t1) * (depth[i] - depth[i - 1]))


def profile(latitudes: list[float], obliquity: float, ls_perihelion: float, eccentricity: float,
            ice_depth: float = 0.2, years: int = 8, steps: int = 24, bottom: float = 40.0) -> dict:
    """Annual max, mean and swing with depth for ice-cemented ground below ``ice_depth``."""
    lat = np.asarray(latitudes, dtype=float)
    res = run_model(Orbit(obliquity, eccentricity, ls_perihelion),
                    Column(lat, ice_depth=np.full(lat.size, ice_depth)),
                    years=years, steps_per_sol=steps, grid=make_grid(50, 0.002, bottom))
    return {"depth_m": res.depth, "tmax_K": res.t_max, "tmean_K": res.t_mean,
            "swing_K": res.t_max - res.t_mean, "surface_mean_K": res.surface_mean}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--years", type=int, default=8)
    ap.add_argument("--steps", type=int, default=24)
    ap.add_argument("--ice-depth", type=float, default=0.2, help="depth to ice-cemented ground, m (0-2)")
    ap.add_argument("--bottom", type=float, default=40.0, help="model bottom, m (15-100)")
    a = ap.parse_args()
    check_inputs(LATITUDES, [c[0] for c in CASES.values()], a.bottom)
    if not 0.0 <= a.ice_depth <= 2.0:
        raise SystemExit("--ice-depth must be within 0-2 m")
    rows = []
    for name, (obl, lsp, e) in CASES.items():
        p = profile(LATITUDES, obl, lsp, e, a.ice_depth, a.years, a.steps, a.bottom)
        z = p["depth_m"]
        for k, lat in enumerate(LATITUDES):
            row = {"case": name, "obliquity": obl, "ls_perihelion": lsp, "lat": lat,
                   "surface_mean_K": round(float(p["surface_mean_K"][k]), 1),
                   "depth_273_m": round(deepest_crossing(z, p["tmax_K"][:, k], 273.0), 3),
                   "depth_250_m": round(deepest_crossing(z, p["tmax_K"][:, k], 250.0), 3)}
            for d in REPORT_DEPTHS:
                i = int(np.argmin(np.abs(z - d)))
                row[f"tmax_{d:.0f}m_K"] = round(float(p["tmax_K"][i, k]), 1)
                row[f"swing_{d:.0f}m_K"] = round(float(p["swing_K"][i, k]), 2)
            rows.append(row)
            print(row)
    out = {"ice_depth_m": a.ice_depth, "bottom_m": a.bottom, "years": a.years, "steps_per_sol": a.steps,
           "annual_skin_depth_ice_m": round(annual_skin_depth(2000.0, 2.0e6), 2),
           "annual_skin_depth_dry_m": round(annual_skin_depth(250.0, 1.2e6), 2), "rows": rows}
    path = ROOT / "data" / "results" / "freezing_depth.json"
    path.write_text(json.dumps(out, indent=1) + "\n")
    print(f"wrote {path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
