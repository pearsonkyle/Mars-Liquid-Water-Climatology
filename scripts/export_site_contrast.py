"""One row per site and factor: the value on brain terrain, around it, and on a random patch.

Joins data/results/terrain_ti_inside_outside.csv (scripts/terrain_thermal.py) and
data/results/regional_water_sites.csv (scripts/regional_water.py) into the long table that the
Mars-Brain-Coral-Network hub reads (columns name, lat, lon, vetting, factor, inside, around, random).

  themis_ti      inside: THEMIS 100 m inertia under the classifier's brain-terrain tiles
                 around: the other tiles of the same HiRISE image (not a ring: the image is the area
                         with a classifier verdict)
                 random: the brain-terrain mask moved to random places in the same image (median over
                         200 moves; random_lo and random_hi are their 2.5 and 97.5 percentiles)
  swim_ci_0_1m,  inside: the SWIM 2.0 pixel (about 3 km) holding the image centre
  swim_ci_1_5m   around: median of SWIM pixels 10 to 30 km from it; random: empty (the map is too coarse)
  weh_mons       inside: Odyssey neutron water-equivalent hydrogen at the image; around and random empty
                 (several hundred km footprint)

Usage:
  python scripts/export_site_contrast.py --out data/results/site_contrast.csv
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

COLUMNS = ["name", "lat", "lon", "vetting", "factor", "inside", "around", "random", "random_lo", "random_hi"]
REGIONAL = {"swim_ci_0_1m": True, "swim_ci_1_5m": True, "swim_neutron": True, "weh_mons": False}


def _clean(v: str | None) -> str:
    return "" if v in (None, "", "nan") else v


def contrast_rows(terrain: list[dict[str, str]], regional: list[dict[str, str]]) -> list[dict[str, str]]:
    out = []
    for r in terrain:
        out.append({"name": r["name"], "lat": r["lat"], "lon": r["lon"], "vetting": r["vetting"],
                    "factor": "themis_ti", "inside": _clean(r["ti_brain"]), "around": _clean(r["ti_other"]),
                    "random": _clean(r.get("ti_random")), "random_lo": _clean(r.get("ti_random_lo")),
                    "random_hi": _clean(r.get("ti_random_hi"))})
    for r in regional:
        for col, has_ring in REGIONAL.items():
            if col not in r:
                continue
            out.append({"name": r["name"], "lat": r["lat"], "lon": r["lon"], "vetting": r["vetting"],
                        "factor": col, "inside": _clean(r[col]),
                        "around": _clean(r.get(f"{col}_ring")) if has_ring else "", "random": "",
                        "random_lo": "", "random_hi": ""})
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--terrain", type=Path, default=Path("data/results/terrain_ti_inside_outside.csv"))
    ap.add_argument("--regional", type=Path, default=Path("data/results/regional_water_sites.csv"))
    ap.add_argument("--out", type=Path, default=Path("data/results/site_contrast.csv"))
    args = ap.parse_args()
    for f in (args.terrain, args.regional):
        if not f.exists():
            raise SystemExit(f"{f} is missing: run scripts/terrain_thermal.py and scripts/regional_water.py first")
    with open(args.terrain, newline="") as fh:
        terrain = list(csv.DictReader(fh))
    with open(args.regional, newline="") as fh:
        regional = list(csv.DictReader(fh))
    rows = contrast_rows(terrain, regional)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {args.out}: {len(rows)} rows")


if __name__ == "__main__":
    sys.exit(main())
