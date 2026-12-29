"""Water and ice proxies at brain terrain images against searched images without it.

Samples published orbital maps (ASU's JMARS map server) at each HiRISE image:
  weh_mons      water-equivalent hydrogen, wt% (Mars Odyssey neutron spectrometer, Wilson et al. 2018;
                about 2 pixels a degree, true resolution several hundred km)
  h2o_grs       H2O, wt% (Odyssey GRS, Boynton et al. 2007; 5 degree cells, mid and low latitudes)
  swim_*        SWIM 2.0 ice consistency, -1 (inconsistent with ice) to +1 (consistent), 0 = no data
                (Morgan et al. 2021; Putzig et al. 2023): neutron, thermal, radar surface power,
                geomorphology and the combined 0-1 m and 1-5 m indices
  dust_index    TES dust cover index (Ruff & Christensen 2002; low = dusty, about 0.94 and below)
and compares the confirmed brain terrain images with (a) the images people rejected and (b) every
searched image where the network found nothing, weighted to the confirmed images' latitudes in 1-degree
bins, and (c) the subset of (b) whose HiRISE title names a glacial host landform (LVF, LDA, CCF).

The maps are far coarser than a HiRISE image: they describe the region an image sits in, not the brain
terrain. Neighbouring images share map cells, so intervals come from resampling 5-degree cells (block
bootstrap), not images. SWIM's geomorphology map counts periglacial landforms, which can include brain
terrain itself, so it is not independent of the detections.

Usage:
  python scripts/regional_water.py data/sites/brain_terrain_sites.csv \
      --statevector ../Mars-Brain-Coral-Network/output/statevector.json
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

LAYERS = {
    # column: (WMS layer, pixels a degree, values to drop)
    "weh_mons": ("mars_odyssey_grs_mons_perc_wt", 2, lambda a: (a <= 0) | (a > 100)),
    "h2o_grs": ("GRS_H2O_conc_numeric", 0.2, lambda a: a < -100),
    "swim_neutron": ("swim_neutron_dataset", 20, lambda a: a == 0),
    "swim_thermal": ("swim_thermal_analysis", 20, lambda a: a == 0),
    "swim_radar": ("swim_radar_surface_pwr_ret", 20, lambda a: a == 0),
    "swim_geomorph": ("swim_geomorphology", 20, lambda a: a == 0),
    "swim_ci_0_1m": ("swim_ice_consistency_0-1m", 20, lambda a: a == 0),
    "swim_ci_1_5m": ("swim_ice_consistency_1-5m", 20, lambda a: a == 0),
    "dust_index": ("TES_dust_index_16ppd_numeric", 16, lambda a: (a <= 0.851) | (a > 1.1)),
}
BAND = (30.0, 50.0)  # |latitude| range compared, per hemisphere
CELL_DEG = 5.0
_GLACIAL_HOST = re.compile(
    r"lineated|valley fill|valley floor material|debris apron|\bapron|crater fill|concentric|glacier|"
    r"viscous flow|tongue-shaped|flow-like|fretted|deuteronilus|protonilus|nilosyrtis|mamers|"
    r"\blda\b|\blvf\b|\bccf\b", re.IGNORECASE)


def is_glacial_host(title: str) -> bool:
    """Same rule as Mars-Brain-Coral-Network climate/detections.py: a host landform, not brain terrain itself."""
    return bool(_GLACIAL_HOST.search(title)) and not re.search(r"brain|aeolis", title, re.IGNORECASE)


def global_map(layer: str, ppd: float, piece_deg: float = 90.0) -> np.ndarray:
    """A whole map, row 0 at 90 N, column 0 at 0 E, fetched in pieces (the server refuses big canvases)."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from fetch_site_thermal import get_map

    w, h = int(round(360 * ppd)), int(round(180 * ppd))
    if w <= 1800:
        return get_map(layer, 0, -90, 360, 90, w, h)
    n = int(round(piece_deg * ppd))
    rows = []
    for north in np.arange(90.0, -90.0, -piece_deg):
        rows.append(np.hstack([get_map(layer, x, north - piece_deg, x + piece_deg, north, n, n)
                               for x in np.arange(0.0, 360.0, piece_deg)]))
    return np.vstack(rows)


def sample_grid(grid: np.ndarray, lat: float, lon: float) -> float:
    ppd = grid.shape[1] / 360.0
    r = int(np.clip((90.0 - lat) * ppd, 0, grid.shape[0] - 1))
    c = int((lon % 360.0) * ppd) % grid.shape[1]
    return float(grid[r, c])


def ring_median(grid: np.ndarray, lat: float, lon: float, r_in_km: float = 10.0, r_out_km: float = 30.0) -> float:
    """Median of the valid map pixels whose centres lie r_in_km to r_out_km from a site (NaN if none)."""
    ppd = grid.shape[1] / 360.0
    km = 59.27  # per degree of latitude
    half = int(np.ceil(r_out_km / km * ppd / max(np.cos(np.radians(lat)), 0.05))) + 1
    r0 = int(np.floor((90.0 - lat) * ppd))
    c0 = int(np.floor((lon % 360.0) * ppd))
    rows = np.clip(np.arange(r0 - half, r0 + half + 1), 0, grid.shape[0] - 1)
    cols = np.arange(c0 - half, c0 + half + 1) % grid.shape[1]
    plat = 90.0 - (rows + 0.5) / ppd
    plon = (np.arange(c0 - half, c0 + half + 1) + 0.5) / ppd
    dy = (plat[:, None] - lat) * km
    dx = (plon[None, :] - (lon % 360.0)) * km * np.cos(np.radians(lat))
    d = np.hypot(dy, dx)
    v = grid[np.ix_(rows, cols)][(d >= r_in_km) & (d <= r_out_km)]
    v = v[np.isfinite(v)]
    return float(np.median(v)) if v.size else float("nan")


def weighted_median(x: np.ndarray, w: np.ndarray) -> float:
    o = np.argsort(x)
    x, cw = np.asarray(x, float)[o], np.cumsum(np.asarray(w, float)[o])
    return float(x[np.searchsorted(cw, 0.5 * cw[-1])])


def latitude_weights(control_lat: np.ndarray, target_lat: np.ndarray, width: float = 1.0) -> np.ndarray:
    """Weights that give the control images the target's latitude distribution (bins of `width` degrees)."""
    lo = np.floor(min(target_lat.min(), control_lat.min()))
    edges = np.arange(lo, max(target_lat.max(), control_lat.max()) + width + 1e-9, width)
    nt, _ = np.histogram(target_lat, edges)
    nc, _ = np.histogram(control_lat, edges)
    k = np.clip(np.digitize(control_lat, edges) - 1, 0, len(nt) - 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        per = np.where(nc > 0, nt / np.maximum(nc, 1), 0.0)
    return per[k]


def cell_of(lat: np.ndarray, lon: np.ndarray) -> np.ndarray:
    row = np.floor((np.asarray(lat) + 90) / CELL_DEG)
    return (row * 1000 + np.floor((np.asarray(lon) % 360) / CELL_DEG)).astype(int)


def _resample(x: np.ndarray, w: np.ndarray, cells: np.ndarray, rng: np.random.Generator) -> float:
    u = np.unique(cells)
    pick = rng.choice(u, u.size)
    idx = np.concatenate([np.flatnonzero(cells == c) for c in pick])
    return weighted_median(x[idx], w[idx]) if w[idx].sum() > 0 else np.nan


def block_bootstrap_median(x: np.ndarray, w: np.ndarray, cells: np.ndarray, n: int = 1000,
                           seed: int = 0) -> tuple[float, float]:
    """68% interval of a weighted median, resampling whole map cells."""
    rng = np.random.default_rng(seed)
    meds = np.array([_resample(x, w, cells, rng) for _ in range(n)])
    lo, hi = np.nanpercentile(meds, [16, 84])
    return float(lo), float(hi)


def block_bootstrap_diff(a: tuple, b: tuple, n: int = 1000, seed: int = 0) -> tuple[float, float, float]:
    """68% interval of median(a) - median(b), each group resampled by cells, and the fraction below zero."""
    rng = np.random.default_rng(seed)
    d = np.array([_resample(*a, rng) - _resample(*b, rng) for _ in range(n)])
    d = d[np.isfinite(d)]
    lo, hi = np.percentile(d, [16, 84])
    return float(lo), float(hi), float((d < 0).mean())


def read_sites(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows or not {"name", "lat", "lon", "vetting"} <= set(rows[0]):
        raise SystemExit(f"{path}: needs columns name, lat, lon, vetting")
    for r in rows:
        if not (-90 <= float(r["lat"]) <= 90 and -360 <= float(r["lon"]) <= 360):
            raise SystemExit(f"{path}: {r['name']} has latitude or longitude out of range")
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sites", type=Path)
    ap.add_argument("--statevector", type=Path, required=True, help="Mars-Brain-Coral-Network output/statevector.json")
    ap.add_argument("--cache", type=Path, default=Path("data/thermal_maps"))
    ap.add_argument("--out", type=Path, default=Path("data/results/regional_water_sites.csv"))
    ap.add_argument("--summary", type=Path, default=Path("data/results/regional_water_summary.json"))
    args = ap.parse_args()
    sites = read_sites(args.sites)
    with open(args.statevector) as fh:
        sv = json.load(fh)
    grids = {}
    for col, (layer, ppd, bad) in LAYERS.items():
        f = args.cache / f"{layer}_{ppd}ppd.npy"
        if not f.exists():
            f.parent.mkdir(parents=True, exist_ok=True)
            np.save(f, global_map(layer, ppd).astype(np.float32))
        g = np.load(f).astype(float)
        g[bad(g)] = np.nan
        grids[col] = g

    def values(lat: float, lon: float) -> dict[str, float]:
        return {c: sample_grid(g, lat, lon) for c, g in grids.items()}

    site_rows = []
    for r in sites:
        la, lo = float(r["lat"]), float(r["lon"])
        v = values(la, lo)
        v.update({f"{c}_ring": ring_median(grids[c], la, lo) for c in grids if LAYERS[c][1] >= 16})
        site_rows.append({"name": r["name"], "lat": r["lat"], "lon": r["lon"], "vetting": r["vetting"],
                          **{k: ("" if np.isnan(x) else round(x, 4)) for k, x in v.items()}})
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(site_rows[0]))
        w.writeheader()
        w.writerows(site_rows)

    vetted = {r["name"] for r in sites}
    empty = [(e["lat"], e["lon"], e.get("title", "")) for k, e in sv["empty"].items()
             if k.replace("_RED", "") not in vetted]
    summary: dict = {"band_abs_lat": BAND, "cell_deg": CELL_DEG, "hemispheres": {}}
    for hemi, sign in (("north", 1), ("south", -1)):
        def in_band(lat: float, s: int = sign) -> bool:
            return BAND[0] <= s * lat <= BAND[1]

        groups = {
            "confirmed": [r for r in sites if r["vetting"] == "yes" and in_band(float(r["lat"]))],
            "rejected": [r for r in sites if r["vetting"] == "no" and in_band(float(r["lat"]))],
        }
        conf_lat = np.array([float(r["lat"]) for r in groups["confirmed"]])
        res: dict = {"n_confirmed": len(groups["confirmed"])}
        if conf_lat.size < 10:
            res["note"] = "too few confirmed images to compare"
            summary["hemispheres"][hemi] = res
            continue
        e_band = [e for e in empty if in_band(e[0])]
        controls = {
            "rejected": ([float(r["lat"]) for r in groups["rejected"]], [float(r["lon"]) for r in groups["rejected"]]),
            "searched_empty": ([e[0] for e in e_band], [e[1] for e in e_band]),
            "searched_empty_glacial_host": ([e[0] for e in e_band if is_glacial_host(e[2])],
                                            [e[1] for e in e_band if is_glacial_host(e[2])]),
        }
        conf = (conf_lat, np.array([float(r["lon"]) for r in groups["confirmed"]]))
        for col in LAYERS:
            xa = np.array([sample_grid(grids[col], la, lo) for la, lo in zip(*conf, strict=True)])
            oka = np.isfinite(xa)
            entry = {"confirmed": {"n": int(oka.sum()), "cells": int(np.unique(cell_of(*conf)[oka]).size),
                                   "median": weighted_median(xa[oka], np.ones(oka.sum())) if oka.any() else None}}
            for name, (clat, clon) in controls.items():
                clat, clon = np.array(clat), np.array(clon)
                if clat.size < 5 or oka.sum() < 10:
                    continue
                xb = np.array([sample_grid(grids[col], la, lo) for la, lo in zip(clat, clon, strict=True)])
                wb = latitude_weights(clat, conf_lat[oka]) if name != "rejected" else np.ones(clat.size)
                okb = np.isfinite(xb) & (wb > 0)
                if okb.sum() < 5:
                    continue
                a = (xa[oka], np.ones(oka.sum()), cell_of(*conf)[oka])
                b = (xb[okb], wb[okb], cell_of(clat, clon)[okb])
                med_b = weighted_median(*b[:2])
                lo, hi, below = block_bootstrap_diff(a, b)
                entry[name] = {"n": int(okb.sum()), "cells": int(np.unique(b[2]).size), "median": med_b,
                               "difference": entry["confirmed"]["median"] - med_b, "diff_68": [lo, hi],
                               "frac_boot_below_0": below}
            res[col] = entry
        summary["hemispheres"][hemi] = res
    args.summary.write_text(json.dumps(summary, indent=1))
    for col, e in summary["hemispheres"]["north"].items():
        if isinstance(e, dict) and "confirmed" in e:
            c = e["confirmed"]
            parts = [f"{col}: confirmed {c['median']:.3g} (n={c['n']}, {c['cells']} cells)"]
            for k in ("rejected", "searched_empty", "searched_empty_glacial_host"):
                if k in e:
                    lo, hi = e[k]["diff_68"]
                    parts.append(f"{k} {e[k]['median']:.3g} d={e[k]['difference']:+.3g} [{lo:+.3g},{hi:+.3g}]")
            print("; ".join(parts))
    print(f"wrote {args.out} and {args.summary}")


if __name__ == "__main__":
    sys.exit(main())
