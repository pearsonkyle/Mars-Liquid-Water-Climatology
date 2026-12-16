"""Surface melting at the brain terrain latitudes, set against Richardson & Mischna (2005).

Richardson & Mischna (2005, JGR 110, E03003; doi 10.1029/2004JE002367) map "transient liquid water potential"
(TLWP) from a GCM: places where the surface rises above 273 K while the surface pressure is above the boiling
pressure (about the triple point). Their runs o25 (25 deg tilt, perihelion Ls 251), o25_pe (25 deg, Ls 71),
o45 (45 deg, Ls 251) and o45_pe (45 deg, Ls 71) all use 6 mbar and e = 0.093.

This script gives the same quantities from this model for 30, 40 and 50 N: the surface's annual maximum, the
sols a year whose surface maximum passes 273 K, the hours above it, the zonal-mean pressure from MOLA, and,
for contrast, how warm ice gets (the equilibrium ice table and ice buried 2 cm down, from the model grids).
It answers whether "transient melting" in that paper means the same thing as melting of ground ice here.

Usage: python scripts/compare_surface_melting.py [--years 3] [--steps 48]
Writes data/results/surface_melting_rm2005.json (read by scripts/validate_model.py).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marsclimate.elevation import TRIPLE_POINT_PA, surface_pressure  # noqa: E402
from marsclimate.orbit import Orbit  # noqa: E402
from marsclimate.thermal import Column, run_model  # noqa: E402

CASES = {  # Richardson & Mischna (2005) Table 1 names
    "o25": (25.19, 251.0),
    "o25_pe": (25.19, 71.0),
    "o45": (45.0, 251.0),
    "o45_pe": (45.0, 71.0),
}
LATITUDES = (30.0, 40.0, 50.0)
ECCENTRICITY = 0.0934
MELT_K = 273.0
INERTIA, ALBEDO = 250.0, 0.25  # the grids' nominal surface


def surface_melt(lat: list[float], obliquity: float, ls_perihelion: float, years: int = 3,
                 steps: int = 48) -> dict[str, list[float]]:
    """Surface annual max [K], sols a year whose maximum passes 273 K, and hours above 273 K, per latitude."""
    if not 0 <= obliquity <= 90:
        raise ValueError("obliquity must be within [0, 90] degrees")
    if any(abs(x) > 90 for x in lat):
        raise ValueError("latitude must be within ±90°")
    orbit = Orbit(obliquity=obliquity, eccentricity=ECCENTRICITY, ls_perihelion=ls_perihelion)
    la = np.asarray(lat, dtype=float)
    run = run_model(orbit, Column(latitude_deg=la, albedo=ALBEDO, thermal_inertia=INERTIA), years=years,
                    steps_per_sol=steps, probe_depth=np.zeros_like(la), thresholds=(MELT_K,))
    daymax = run.probe["daily_max"]  # (sols, lat)
    return {
        "surface_max_K": [round(float(v), 1) for v in run.surface_max],
        "sols_above_273": [int(v) for v in (daymax >= MELT_K).sum(axis=0)],
        "hours_above_273": [round(float(v), 0) for v in run.probe["hours_above"][0]],
    }


def grid_value(path: Path, key: str, obliquity: float, ls_perihelion: float, lat: float) -> float | None:
    """One value from a freeze-thaw grid (nominal surface) at the nearest latitude, or None if absent."""
    if not path.exists():
        return None
    with np.load(path) as d:
        i = int(np.argmin(np.abs(d["ls_perihelion"] - ls_perihelion)))
        j = int(np.argmin(np.abs(d["obliquity"] - obliquity)))
        k = int(np.argmin(np.abs(d["lat"] - lat)))
        v = float(d[key][i, j, k])
    return None if np.isnan(v) else round(v, 2)


def band_pressure(lat: float, mola: Path) -> float | None:
    """Zonal-mean surface pressure [Pa] at a latitude from the MOLA grid."""
    if not mola.exists():
        return None
    with np.load(mola) as d:
        k = int(np.argmin(np.abs(d["lat"] - lat)))
        h = float(np.nanmean(d["elevation"][k]))
    return round(float(surface_pressure(h)), 0)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--years", type=int, default=3)
    ap.add_argument("--steps", type=int, default=48, help="time steps per sol")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "results" / "surface_melting_rm2005.json")
    args = ap.parse_args(argv)
    if not 1 <= args.years <= 10 or not 12 <= args.steps <= 192:
        sys.exit("--years must be 1 to 10 and --steps 12 to 192")
    res = ROOT / "data" / "results"
    rows = []
    for name, (obl, lsp) in CASES.items():
        s = surface_melt(list(LATITUDES), obl, lsp, args.years, args.steps)
        for q, lat in enumerate(LATITUDES):
            rows.append({
                "case": name, "obliquity": obl, "ls_perihelion": lsp, "lat": lat,
                "surface_max_K": s["surface_max_K"][q], "sols_above_273": s["sols_above_273"][q],
                "hours_above_273": s["hours_above_273"][q],
                "pressure_Pa": band_pressure(lat, res / "mola_elevation_0p5deg.npz"),
                "ice_table_m": grid_value(res / "freeze_thaw_grid.npz", "z_ice", obl, lsp, lat),
                "ice_table_max_K": grid_value(res / "freeze_thaw_grid.npz", "tmax_ice", obl, lsp, lat),
                "ice_2cm_max_K": grid_value(res / "freeze_thaw_buried_0p02m.npz", "tmax_ice", obl, lsp, lat),
            })
    out = {"source": "Richardson & Mischna 2005, JGR 110, E03003, doi:10.1029/2004JE002367",
           "criterion": "surface temperature above 273 K with surface pressure above the triple point "
                        f"({TRIPLE_POINT_PA} Pa)",
           "surface": {"thermal_inertia": INERTIA, "albedo": ALBEDO, "eccentricity": ECCENTRICITY},
           "rows": rows}
    args.out.write_text(json.dumps(out, indent=1))
    print(f"{'case':7} {'lat':>4} {'Tsurf max':>9} {'sols>273':>8} {'h>273':>6} {'P Pa':>6} "
          f"{'ice z m':>7} {'ice max':>7} {'2cm max':>7}")
    for r in rows:
        print(f"{r['case']:7} {r['lat']:4.0f} {r['surface_max_K']:9.1f} {r['sols_above_273']:8d} "
              f"{r['hours_above_273']:6.0f} {r['pressure_Pa'] or float('nan'):6.0f} "
              f"{r['ice_table_m'] if r['ice_table_m'] is not None else float('nan'):7.2f} "
              f"{r['ice_table_max_K'] if r['ice_table_max_K'] is not None else float('nan'):7.1f} "
              f"{r['ice_2cm_max_K'] if r['ice_2cm_max_K'] is not None else float('nan'):7.1f}")


if __name__ == "__main__":
    main()
