"""Albedo and thermal inertia at a list of sites, from published maps.

Writes the input table of scripts/run_sites.py. For each site (name, lat, lon, elevation_m):
  albedo            TES Lambert albedo, 7.4 km (Christensen et al. 2001), USGS Astrogeology mosaic
  tes_ti_night/day  TES thermal inertia, 20 pixels a degree (Putzig & Mellon 2007), median of 3 x 3 cells
  themis_ti_*       THEMIS quantitative thermal inertia, 100 m (ASU global mosaic): median within 2.5 km of
                    the site and in a ring 5 to 9 km out
  thermal_inertia   THEMIS where at least 20 pixels are valid, otherwise TES nightside (named in ti_source)

The TES and THEMIS maps come from ASU's map server (ms-mars.mars.asu.edu, the JMARS WMS) as VICAR images.
Values are apparent thermal inertia in J m-2 K-1 s-1/2.

Usage:
  python scripts/fetch_site_thermal.py sites_in.csv --out data/sites/brain_terrain_sites.csv
"""
from __future__ import annotations

import argparse
import csv
import http.client
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

WMS = ("https://ms-mars.mars.asu.edu/?SERVICE=WMS&REQUEST=GetMap&FORMAT=image/vicar&SRS=JMARS:4"
       "&STYLES=&VERSION=1.1.1")
# where planetarymaps.usgs.gov/mosaic/ points (the redirect itself answers 403 to scripts)
TES_ALBEDO_URL = ("https://asc-pds-services.s3.us-west-2.amazonaws.com/mosaic/"
                  "Mars_MGS_TES_Albedo_mosaic_global_7410m.tif")
MARS_KM_PER_DEG = 59.27  # 3396.19 km radius
THEMIS_PPD = 593  # the THEMIS mosaic's resolution
WINDOW_DEG = 0.15  # half-width of the THEMIS window
VICAR_TYPES = {"BYTE": "u1", "HALF": "<i2", "FULL": "<i4", "REAL": "<f4", "DOUB": "<f8"}


def parse_vicar(buf: bytes) -> np.ndarray:
    """One-band VICAR image (as the JMARS WMS returns it) to a 2-D array, first line at the north."""
    head = buf[:4096].decode("latin1")
    if not head.startswith("LBLSIZE="):
        raise ValueError("not a VICAR image")
    lbl = int(head.split("LBLSIZE=")[1].split()[0])
    items = dict(t.split("=", 1) for t in head[:lbl].split() if "=" in t)
    fmt = items["FORMAT"].strip("'")
    nl, ns = int(items["NL"]), int(items["NS"])
    if int(items.get("NB", "1")) != 1 or items.get("ORG", "'BSQ'").strip("'") != "BSQ":
        raise ValueError("only one-band BSQ images are read")
    dtype = np.dtype(VICAR_TYPES[fmt])
    if items.get("INTFMT", "'LOW'").strip("'") == "HIGH" and dtype.kind in "iu":
        dtype = dtype.newbyteorder(">")
    if items.get("REALFMT", "'RIEEE'").strip("'") == "IEEE" and dtype.kind == "f":
        dtype = dtype.newbyteorder(">")
    n = nl * ns * dtype.itemsize
    if len(buf) < lbl + n:
        raise ValueError("VICAR image is truncated")
    return np.frombuffer(buf[lbl:lbl + n], dtype).reshape(nl, ns).astype(np.float64)


def _get(url: str, tries: int = 5) -> bytes:
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=300) as resp:
                return resp.read()
        except (OSError, http.client.HTTPException) as err:  # a cut-off answer is retried too
            if k == tries - 1:
                raise
            print(f"retry after {err}", flush=True)
            time.sleep(5 * (k + 1))
    raise RuntimeError("unreachable")


def get_map(layer: str, west: float, south: float, east: float, north: float, width: int, height: int) -> np.ndarray:
    """A numeric WMS layer over a longitude (0-360 east) and latitude box."""
    url = f"{WMS}&LAYERS={layer}&BBOX={west},{south},{east},{north}&WIDTH={width}&HEIGHT={height}"
    return parse_vicar(_get(url))


def tes_global(layer: str) -> np.ndarray:
    """A whole TES map at 20 pixels a degree, row 0 at 90 N, column 0 at 0 E; 0 means no data."""
    rows = []
    for south in (0, -90):
        rows.append(np.hstack([get_map(layer, w, south, w + 180, south + 90, 3600, 1800) for w in (0, 180)]))
    return np.vstack(rows)


def tes_at(grid: np.ndarray, lat: float, lon: float) -> float:
    """Median of the valid cells in the 3 x 3 block around a site (NaN if none)."""
    ppd = grid.shape[1] / 360.0
    r = int(np.clip((90.0 - lat) * ppd, 0, grid.shape[0] - 1))
    c = int((lon % 360.0) * ppd)
    cols = [(c + k) % grid.shape[1] for k in (-1, 0, 1)]
    block = grid[max(r - 1, 0):r + 2][:, cols]
    block = block[block > 0]
    return float(np.median(block)) if block.size else float("nan")


def ring_medians(window: np.ndarray, lat: float) -> tuple[float, float]:
    """Median within 2.5 km of the window's centre and in the ring 5-9 km out; NaN with under 20 pixels."""
    n = window.shape[0]
    yy, xx = np.mgrid[0:n, 0:n] - (n - 1) / 2.0
    km_per_px = 2 * WINDOW_DEG * MARS_KM_PER_DEG / n
    r_km = np.hypot(yy * km_per_px, xx * km_per_px * np.cos(np.radians(lat)))
    out = []
    for sel in (r_km <= 2.5, (r_km > 5) & (r_km < 9)):
        v = window[sel]
        v = v[np.isfinite(v)]
        out.append(float(np.median(v)) if v.size >= 20 else float("nan"))
    return out[0], out[1]


def read_sites(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    for key in ("name", "lat", "lon", "elevation_m"):
        if not rows or key not in rows[0]:
            raise SystemExit(f"{path}: needs columns name, lat, lon, elevation_m")
    for r in rows:
        lat, lon, elev = float(r["lat"]), float(r["lon"]), float(r["elevation_m"])
        if not (-90 <= lat <= 90 and -360 <= lon <= 360 and -9000 <= elev <= 22000):
            raise SystemExit(f"{path}: {r['name']} has lat, lon or elevation out of range")
    return rows


def albedo_map(cache: Path) -> tuple[np.ndarray, float, float, float]:
    """TES albedo grid (row 0 at 90 N, column 0 at 180 W) with its cell size in degrees; downloaded once."""
    import rasterio  # optional dependency, as for scripts/fetch_mola.py

    if not cache.exists():
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_bytes(_get(TES_ALBEDO_URL))
    with rasterio.open(cache) as src:
        a = src.read(1).astype(np.float64)
        a[a < -1e30] = np.nan
        return a, 180.0 / a.shape[0], -180.0, 90.0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sites", type=Path, help="CSV with name, lat, lon, elevation_m (other columns are kept)")
    ap.add_argument("--out", type=Path, default=Path("data/sites/sites_thermal.csv"))
    ap.add_argument("--cache", type=Path, default=Path("data/thermal_maps"))
    args = ap.parse_args()
    rows = read_sites(args.sites)
    alb, cell, lon0, lat0 = albedo_map(args.cache / "tes_albedo_7410m.tif")
    tes = {}
    for side in ("night", "day"):
        f = args.cache / f"tes_{side}side_ti_putzig_2007.npy"
        if not f.exists():
            np.save(f, tes_global(f"tes_{side}side_ti_putzig_2007").astype(np.float32))
        tes[side] = np.load(f)
    n_px = int(round(2 * WINDOW_DEG * THEMIS_PPD))
    for i, r in enumerate(rows):
        lat, lon = float(r["lat"]), float(r["lon"]) % 360.0
        ar = int((lat0 - lat) / cell)
        ac = int((((lon + 180.0) % 360.0) - 180.0 - lon0) / cell)
        r["albedo"] = f"{alb[ar, ac]:.3f}"
        r["tes_ti_night"] = f"{tes_at(tes['night'], lat, lon):.0f}"
        r["tes_ti_day"] = f"{tes_at(tes['day'], lat, lon):.0f}"
        w = get_map("thm_ti_100m_32bit", lon - WINDOW_DEG, lat - WINDOW_DEG, lon + WINDOW_DEG, lat + WINDOW_DEG,
                    n_px, n_px)
        w[w <= 0] = np.nan
        centre, ring = ring_medians(w, lat)
        r["themis_ti_centre5km"] = f"{centre:.0f}"
        r["themis_ti_annulus_5_9km"] = f"{ring:.0f}"
        use_themis = np.isfinite(centre)
        r["thermal_inertia"] = f"{np.clip(centre if use_themis else float(r['tes_ti_night']), 20, 3000):.0f}"
        r["ti_source"] = "THEMIS 100 m, 5 km median" if use_themis else "TES nightside 2007"
        if i % 25 == 0:
            print(f"{i}/{len(rows)}", flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    sys.exit(main())
