"""Neighbouring HiRISE images with no brain terrain: THEMIS inertia farther from the mask than the image itself.

For each vetted site in data/results/terrain_ti_inside_outside.csv (scripts/terrain_thermal.py), finds the
HiRISE images that Mars-Brain-Coral-Network's classifier searched and found empty (statevector.json, "empty"),
5 to 30 km from the site's centre (the nearest few), and takes the median THEMIS inertia (100 m mosaic) over
each one's footprint. Images the classifier flagged anywhere are never used as neighbours, so the control is
ground that the classifier sees as not brain terrain. Writes one row per neighbour and a summary per vetting:
brain terrain minus the neighbours' median, and the rest of the site's image minus it.

Usage:
  python scripts/neighbour_images.py --statevector ../Mars-Brain-Coral-Network/output/statevector.json
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from terrain_thermal import (  # noqa: E402
    PDS,
    THEMIS_PPD,
    cached,
    latlon_pixel,
    parse_label,
    rdr_dir,
    themis_window,
)

R_MARS_KM = 3389.5
MARGIN = 0.01  # degrees of THEMIS window around a neighbour's footprint


def distance_km(lat: float, lon: float, lats: np.ndarray, lons: np.ndarray) -> np.ndarray:
    """Great-circle distance (km) from one point to many (degrees, east longitude)."""
    p1, p2 = np.radians(lat), np.radians(np.asarray(lats, float))
    dl = np.radians(np.asarray(lons, float) - lon)
    h = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * R_MARS_KM * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def neighbours(lat: float, lon: float, empty: dict, band_km: tuple[float, float], exclude: set[str],
               nearest: int = 5) -> list[dict]:
    """The nearest searched-empty images between band_km[0] and band_km[1] from (lat, lon), not in exclude."""
    names = [k.replace("_RED", "") for k in empty]
    lats = np.array([float(v["lat"]) for v in empty.values()])
    lons = np.array([float(v["lon"]) for v in empty.values()])
    d = distance_km(lat, lon, lats, lons)
    order = np.argsort(d)
    out = []
    for i in order:
        if d[i] > band_km[1]:
            break
        if d[i] >= band_km[0] and names[i] not in exclude:
            out.append({"name": names[i], "lat": float(lats[i]), "lon": float(lons[i]) % 360,
                        "distance_km": float(d[i])})
        if len(out) == nearest:
            break
    return out


def footprint_median(lab: dict[str, float], grid: np.ndarray, north: float, west: float,
                     ppd: float) -> tuple[float, int]:
    """Median of the grid's finite pixels whose centres fall inside the HiRISE image, and their count."""
    r, c = np.mgrid[0:grid.shape[0], 0:grid.shape[1]]
    line, sample = latlon_pixel(lab, north - (r + 0.5) / ppd, west + (c + 0.5) / ppd)
    inside = (line >= 0) & (line < lab["LINES"]) & (sample >= 0) & (sample < lab["LINE_SAMPLES"])
    v = grid[inside & np.isfinite(grid)]
    return (float(np.median(v)) if v.size else float("nan")), int(v.size)


def neighbour_ti(name: str, cache: Path) -> tuple[float, int]:
    """Median THEMIS inertia over one HiRISE image's footprint (NaN when the label or the map is unavailable)."""
    try:
        lab = parse_label(cached(f"{PDS}/RDR/{rdr_dir(name)}/{name}_RED.LBL", cache / f"{name}_RED.LBL")
                          .decode("latin1"))
    except (ValueError, OSError):
        return float("nan"), 0
    north, south = lab["MAXIMUM_LATITUDE"] + MARGIN, lab["MINIMUM_LATITUDE"] - MARGIN
    west, east = lab["WESTERNMOST_LONGITUDE"] - MARGIN, lab["EASTERNMOST_LONGITUDE"] + MARGIN
    if east < west:
        east += 360.0
    w, h = max(int(round((east - west) * THEMIS_PPD)), 2), max(int(round((north - south) * THEMIS_PPD)), 2)
    grid = themis_window(cache / f"{name}_themis_ti_m{MARGIN:g}.npy", west, south, east, north, w, h)
    if grid is None:
        return float("nan"), 0
    grid = grid.astype(float)
    grid[grid <= 0] = np.nan
    return footprint_median(lab, grid, north, west, w / (east - west))


def summary(rows: list[dict], sites: list[dict]) -> dict:
    """Per vetting: brain terrain and the rest of the image against the median of each site's neighbours."""
    per: dict[str, list[float]] = {}
    for r in rows:
        if np.isfinite(r["ti_neighbour"]):
            per.setdefault(r["site"], []).append(r["ti_neighbour"])
    out = {}
    for v in ("yes", "maybe", "no"):
        sel = [s for s in sites if s["vetting"] == v and s["name"] in per]
        if len(sel) < 5:
            continue
        nb = np.array([np.median(per[s["name"]]) for s in sel])
        brain = np.array([float(s["ti_brain"]) for s in sel])
        other = np.array([float(s["ti_other"]) for s in sel])
        res = {"sites": len(sel), "neighbours": int(sum(len(per[s["name"]]) for s in sel)),
               "ti_neighbours_median": float(np.median(nb))}
        for key, x in (("brain_minus_neighbours", brain - nb), ("other_minus_neighbours", other - nb)):
            res[key] = {"median": float(np.median(x)), "relative": float(np.median(x / nb)),
                        "lower_share": float((x < 0).mean()), "p": float(stats.wilcoxon(x).pvalue)}
        out[v] = res
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--statevector", type=Path, required=True)
    ap.add_argument("--terrain", type=Path, default=Path("data/results/terrain_ti_inside_outside.csv"))
    ap.add_argument("--cache", type=Path, default=Path("data/thermal_maps/hirise"))
    ap.add_argument("--band", type=float, nargs=2, default=(5.0, 30.0), metavar=("MIN_KM", "MAX_KM"))
    ap.add_argument("--nearest", type=int, default=5)
    ap.add_argument("--out", type=Path, default=Path("data/results/neighbour_images.csv"))
    ap.add_argument("--summary", type=Path, default=Path("data/results/neighbour_images.json"))
    args = ap.parse_args()
    lo, hi = args.band
    if not 0 <= lo < hi <= 500:
        raise SystemExit(f"--band must satisfy 0 <= MIN < MAX <= 500 km, got {lo} {hi}")
    if args.nearest < 1:
        raise SystemExit("--nearest must be at least 1")
    with open(args.statevector) as fh:
        sv = json.load(fh)
    flagged = {k.replace("_RED", "") for k in sv["data"]}
    with open(args.terrain, newline="") as fh:
        sites = [r for r in csv.DictReader(fh) if r["vetting"] in ("yes", "maybe", "no")]
    args.cache.mkdir(parents=True, exist_ok=True)
    rows = []
    for k, s in enumerate(sites):
        for n in neighbours(float(s["lat"]), float(s["lon"]), sv["empty"], (lo, hi), flagged, args.nearest):
            ti, px = neighbour_ti(n["name"], args.cache)
            rows.append({"site": s["name"], "vetting": s["vetting"], "neighbour": n["name"],
                         "distance_km": round(n["distance_km"], 2), "ti_neighbour": round(ti, 1), "px": px})
        if k % 20 == 0:
            print(f"{k}/{len(sites)} sites: {len(rows)} neighbours", flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["site", "vetting", "neighbour", "distance_km", "ti_neighbour", "px"])
        w.writeheader()
        w.writerows(rows)
    out = {"band_km": [lo, hi], "nearest": args.nearest, "groups": summary(rows, sites)}
    args.summary.write_text(json.dumps(out, indent=1))
    for v, g in out["groups"].items():
        b, o = g["brain_minus_neighbours"], g["other_minus_neighbours"]
        print(f"{v}: {g['sites']} sites, {g['neighbours']} neighbours; brain - neighbours {b['median']:+.1f} "
              f"({100 * b['relative']:+.1f}%, p {b['p']:.2g}); rest - neighbours {o['median']:+.1f} "
              f"({100 * o['relative']:+.1f}%, p {o['p']:.2g})")
    print(f"wrote {args.out}, {args.summary}")


if __name__ == "__main__":
    sys.exit(main())
