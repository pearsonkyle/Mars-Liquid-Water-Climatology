"""Annual surface temperatures for chosen latitudes, orbit, surface and dust.

The quickest way to try the thermal model: no ice, flat ground, one table per run.

Usage:
  python scripts/surface_temperature.py --lat 0 22 40 --dust none clear typical dusty storm
  python scripts/surface_temperature.py --lat 40 --obliquity 35 --perihelion 71 --tau 2.5 --csv out.csv
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from marsclimate.dust import DUST_SCENARIOS, Dust  # noqa: E402
from marsclimate.orbit import Orbit  # noqa: E402
from marsclimate.thermal import Column, run_model  # noqa: E402


def dust_for(name: str) -> Dust | None:
    """'none' is a clear sky; 'tau=X' is a custom optical depth; otherwise a named scenario."""
    if name == "none":
        return None
    if name.startswith("tau="):
        return Dust(tau=float(name[4:]))
    return DUST_SCENARIOS[name]


def surface_table(latitudes: list[float], obliquity: float, ls_perihelion: float, eccentricity: float,
                  albedo: float, inertia: float, scenarios: list[str], years: int = 3,
                  steps: int = 48) -> list[dict[str, float | str]]:
    """One row per (dust scenario, latitude): annual min, mean and max surface temperature [K]."""
    orbit = Orbit(obliquity=obliquity, eccentricity=eccentricity, ls_perihelion=ls_perihelion)
    lat = np.asarray(latitudes, dtype=float)
    rows: list[dict[str, float | str]] = []
    for name in scenarios:
        dust = dust_for(name)
        run = run_model(orbit, Column(latitude_deg=lat, albedo=albedo, thermal_inertia=inertia, dust=dust),
                        years=years, steps_per_sol=steps)
        for j, la in enumerate(lat):
            rows.append({"dust": name, "tau": 0.0 if dust is None else dust.tau, "lat": float(la),
                         "t_min": float(run.surface_min[j]), "t_mean": float(run.surface_mean[j]),
                         "t_max": float(run.surface_max[j])})
    return rows


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lat", type=float, nargs="+", default=[0.0, 22.0, 40.0, -40.0])
    ap.add_argument("--obliquity", type=float, default=25.19)
    ap.add_argument("--perihelion", type=float, default=251.0, help="Ls of perihelion [deg]; today 251")
    ap.add_argument("--eccentricity", type=float, default=0.0934)
    ap.add_argument("--albedo", type=float, default=0.25)
    ap.add_argument("--inertia", type=float, default=250.0, help="thermal inertia [J m-2 K-1 s-1/2]")
    ap.add_argument("--dust", nargs="+", default=["none", *DUST_SCENARIOS],
                    help=f"scenarios: none, {', '.join(DUST_SCENARIOS)}")
    ap.add_argument("--tau", type=float, default=None, help="add a custom dust optical depth")
    ap.add_argument("--years", type=int, default=3)
    ap.add_argument("--steps", type=int, default=48, help="time steps per sol")
    ap.add_argument("--csv", type=Path, default=None)
    args = ap.parse_args(argv)
    if any(abs(v) > 90 for v in args.lat):
        ap.error("--lat must be within [-90, 90]")
    if not 0 <= args.obliquity <= 90:
        ap.error("--obliquity must be within [0, 90]")
    if not 0 <= args.eccentricity < 0.3:
        ap.error("--eccentricity must be within [0, 0.3)")
    if not 0 <= args.albedo <= 1 or args.inertia <= 0:
        ap.error("--albedo must be in [0, 1] and --inertia positive")
    if not 1 <= args.years <= 20 or not 12 <= args.steps <= 480:
        ap.error("--years must be 1-20 and --steps 12-480")
    unknown = [d for d in args.dust if d != "none" and d not in DUST_SCENARIOS]
    if unknown:
        ap.error(f"unknown dust scenario(s): {unknown}")
    if args.tau is not None:
        if not 0 < args.tau <= 10:
            ap.error("--tau must be within (0, 10]")
        args.dust.append(f"tau={args.tau:g}")
    return args


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    rows = surface_table(args.lat, args.obliquity, args.perihelion, args.eccentricity, args.albedo,
                         args.inertia, args.dust, args.years, args.steps)
    print(f"{'dust':>10} {'tau':>5} {'lat':>6} {'min K':>7} {'mean K':>7} {'max K':>7}")
    for r in rows:
        print(f"{r['dust']:>10} {r['tau']:5.2f} {r['lat']:6.1f} {r['t_min']:7.1f} {r['t_mean']:7.1f} {r['t_max']:7.1f}")
    if args.csv:
        with open(args.csv, "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
        print("wrote", args.csv)


if __name__ == "__main__":
    main()
