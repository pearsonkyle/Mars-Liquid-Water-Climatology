"""Follow a model grid through the last 20 Myr of Mars orbital history.

Downloads the Laskar et al. (2004) Mars solution from IMCCE on first use (into data/laskar/,
not committed), interpolates the equilibrium ice table and the ice-at-2-cm freeze-thaw grid
at every 1 kyr step, and writes

  data/results/freeze_thaw_history.csv   time with shallow ice, with crossings, and total cycles, by latitude
  data/results/freeze_thaw_bands.json    the same totals averaged over each --band

Usage:
  python scripts/follow_history.py
  python scripts/follow_history.py --threshold 273 --band north 33.7 45.4 --band south -49.1 -29.8
  python scripts/follow_history.py --grid data/results/dust/ice_storm.npz \
      --buried data/results/dust/buried_0p02m_storm.npz --tag storm
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import urllib.request
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from marsclimate.history import (  # noqa: E402
    LASKAR_URL,
    band_totals,
    follow_history,
    history_summary,
    load_laskar,
)

NO_ICE_DEPTH_M = 50.0
# 5-95% of confirmed detections and stronger candidates at 25-60° latitude (Mars-Brain-Coral-Network)
DEFAULT_BANDS = {"north": (33.7, 45.4), "south": (-49.1, -29.8)}


def fetch_laskar(dest: Path) -> Path:
    """Download the La2004 Mars file once; later runs use the local copy."""
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(LASKAR_URL, timeout=120) as resp, open(dest, "wb") as fh:
            fh.write(resp.read())
    return dest


def load_grids(grid: Path, buried: Path, threshold: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """(lat, obliquity axis, ice-table depth grid, cycles grid) with perihelion cases Ls 251, 71."""
    with np.load(grid) as g, np.load(buried) as b:
        for f in (g, b):
            if not np.allclose(f["ls_perihelion"], [251.0, 71.0]):
                raise SystemExit("grids must hold perihelion cases Ls 251 and Ls 71, in that order")
        if not (np.array_equal(g["lat"], b["lat"]) and np.array_equal(g["obliquity"], b["obliquity"])):
            raise SystemExit("the two grids must share latitudes and obliquities")
        thresholds = [float(t) for t in b["thresholds"]]
        if threshold not in thresholds:
            raise SystemExit(f"--threshold must be one of {thresholds}")
        z = np.nan_to_num(g["z_ice"], nan=NO_ICE_DEPTH_M)
        cyc = b["cycles"][:, :, thresholds.index(threshold)]
        return g["lat"], g["obliquity"], z, cyc


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--laskar", type=Path, default=Path("data/laskar/INSOLN.LA2004.MARS.ASC"))
    ap.add_argument("--grid", type=Path, default=Path("data/results/freeze_thaw_grid.npz"))
    ap.add_argument("--buried", type=Path, default=Path("data/results/freeze_thaw_buried_0p02m.npz"))
    ap.add_argument("--threshold", type=float, default=250.0, help="freeze-thaw temperature [K]: 250 or 273")
    ap.add_argument("--myr", type=float, nargs="+", default=[5, 20], help="time windows [Myr], at most 20")
    ap.add_argument("--band", nargs=3, action="append", metavar=("NAME", "LAT1", "LAT2"),
                    help="latitude band to total over (repeatable); default: the brain terrain bands")
    ap.add_argument("--tag", default="", help="suffix for the output files")
    ap.add_argument("--out-dir", type=Path, default=Path("data/results"))
    args = ap.parse_args()
    if any(not 0 < m <= 20 for m in args.myr):
        raise SystemExit("--myr values must be in (0, 20]")
    bands = DEFAULT_BANDS
    if args.band:
        try:
            bands = {name: (float(a), float(b)) for name, a, b in args.band}
        except ValueError as err:
            raise SystemExit("--band takes a name and two latitudes in degrees") from err
        if any(abs(v) > 90 for pair in bands.values() for v in pair):
            raise SystemExit("--band latitudes must be within [-90, 90]")

    lat, obl, z_grid, cyc_grid = load_grids(args.grid, args.buried, args.threshold)
    history = load_laskar(fetch_laskar(args.laskar)).since(max(args.myr))
    z, cyc = follow_history(history, obl, z_grid, cyc_grid)
    windows = tuple(args.myr)
    rows = history_summary(history, lat, z, cyc, windows)
    totals = band_totals(history, lat, z, cyc, bands, windows)

    suffix = f"_{args.tag}" if args.tag else ""
    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = args.out_dir / f"freeze_thaw_history{suffix}.csv"
    with open(out_csv, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(rows)
        for i in range(lat.size):
            wr.writerow([f"{rows[k][i]:.6g}" for k in rows])
    meta = {"threshold_K": args.threshold, "grid": str(args.grid), "buried": str(args.buried),
            "laskar": LASKAR_URL, "bands": totals}
    out_json = args.out_dir / f"freeze_thaw_bands{suffix}.json"
    out_json.write_text(json.dumps(meta, indent=1))
    print(json.dumps(totals, indent=1))
    print("wrote", out_csv, out_json)


if __name__ == "__main__":
    main()
