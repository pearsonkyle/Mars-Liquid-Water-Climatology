"""Candidate brain terrain images (flagged by the network, not vetted by people) as a site table.

Reads Mars-Brain-Coral-Network's output/statevector.json and writes name, lat, lon, vetting
("candidate"), segmentation_percent and strength (strong at 0.5% of the image segmented or more, weak at
0.05% or more, the split of that repository's plot_map.py and climate/detections.py), keeping images that
have a classifier mask and are not in the vetted table.

Usage:
  python scripts/export_candidates.py --statevector ../Mars-Brain-Coral-Network/output/statevector.json \
      --masks ../Mars-Brain-Coral-Network/output --out data/sites/candidate_sites.csv
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

STRONG, WEAK = 0.5, 0.05


def candidate_rows(flagged: dict, vetted: set[str], has_mask) -> list[dict]:
    out = []
    for key, v in flagged.items():
        name = key.replace("_RED", "")
        lat, lon = float(v["lat"]), float(v["lon"])
        if name in vetted or not has_mask(name) or not (-90 <= lat <= 90):
            continue
        pct = float(v.get("segmentation_percent", 0.0))
        out.append({"name": name, "lat": f"{lat:.4f}", "lon": f"{lon % 360:.4f}", "vetting": "candidate",
                    "segmentation_percent": f"{pct:.4f}",
                    "strength": "strong" if pct >= STRONG else ("weak" if pct >= WEAK else "faint")})
    return out


def latitude_band(rows: list[dict], lo: float, hi: float) -> list[dict]:
    """Rows with lo <= |lat| <= hi (both hemispheres)."""
    return [r for r in rows if lo <= abs(float(r["lat"])) <= hi]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--statevector", type=Path, required=True)
    ap.add_argument("--masks", type=Path, required=True)
    ap.add_argument("--vetted", type=Path, default=Path("data/sites/brain_terrain_sites.csv"))
    ap.add_argument("--out", type=Path, default=Path("data/sites/candidate_sites.csv"))
    ap.add_argument("--midlat-out", type=Path, default=Path("data/sites/candidate_sites_midlat.csv"),
                    help="the candidates at 25-60 degrees latitude, north and south (input to terrain_thermal.py)")
    ap.add_argument("--band", type=float, nargs=2, default=(25.0, 60.0), metavar=("LO", "HI"))
    args = ap.parse_args()
    lo, hi = args.band
    if not 0 <= lo < hi <= 90:
        raise SystemExit(f"--band must satisfy 0 <= LO < HI <= 90 degrees, got {lo} {hi}")
    with open(args.statevector) as fh:
        flagged = json.load(fh)["data"]
    with open(args.vetted, newline="") as fh:
        vetted = {r["name"] for r in csv.DictReader(fh)}

    def has_mask(name: str) -> bool:
        return (args.masks / f"{name}_RED" / f"{name}_RED_classifier_mask.png").exists()

    rows = candidate_rows(flagged, vetted, has_mask)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    band = latitude_band(rows, lo, hi)
    with open(args.midlat_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(band)
    print(f"wrote {args.midlat_out}: {len(band)} candidates at |lat| {lo:g}-{hi:g}")
    n = {s: sum(r["strength"] == s for r in rows) for s in ("strong", "weak", "faint")}
    print(f"wrote {args.out}: {len(rows)} candidates ({n})")


if __name__ == "__main__":
    sys.exit(main())
