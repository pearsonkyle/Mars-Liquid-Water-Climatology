"""Build the explorer's normal map from the HRSC-MOLA blended elevation model.

Reads an overview of the USGS HRSC-MOLA blend DEM (the same file scripts/fetch_mola.py uses), averages it onto a
--width x --width/2 grid (north up, from 180 W, like the colour map), and turns slopes on the sphere into
tangent-space normals: x east, y north, z up, each stored as (n + 1) / 2 in a byte. Slopes are multiplied by
--exaggeration so relief shows on a whole-planet globe; the default 6 is written into Methods.

Usage: python scripts/make_normal_map.py [--width 4096] [--exaggeration 6] [--out web/public/textures/mars_normal.jpg]
Needs the optional extra: pip install -e ".[dem]" (rasterio) and Pillow.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np

URL = ("https://asc-pds-services.s3.us-west-2.amazonaws.com/mosaic/Mars/HRSC_MOLA_Blend/"
       "Mars_HRSC_MOLA_BlendDEM_Global_200mp_v2.tif.ovr")
OVERVIEW_LEVEL = 2  # 6670 x 3335 pixels, about 0.054 degree
NODATA = -32768
MARS_RADIUS_M = 3396190.0
WIDTH_RANGE = (256, 8192)
EXAGGERATION_RANGE = (0.1, 50.0)
MIN_COSLAT = float(np.cos(np.radians(87.0)))


def normals(z: np.ndarray, exaggeration: float) -> np.ndarray:
    """Unit normals (rows x cols x 3; east, north, up) of a global grid of heights in metres.

    Rows run north to south at cell centres, columns east from 180 W and wrap. Central differences on the
    sphere: d/dx_east = dz/dlon / (R cos lat), d/dy_north = dz/dlat / R. Polar rows use one-sided differences.
    cos lat is held at or above cos 87° so the few rows nearest each pole do not turn noise into streaks.
    """
    rows, cols = z.shape
    dlat = np.pi / rows
    dlon = 2 * np.pi / cols
    lat = np.pi / 2 - (np.arange(rows) + 0.5) * dlat
    coslat = np.maximum(np.cos(lat), MIN_COSLAT)[:, None]
    dz_east = (np.roll(z, -1, axis=1) - np.roll(z, 1, axis=1)) / (2 * MARS_RADIUS_M * coslat * dlon)
    dz_north = np.empty_like(z, dtype=float)
    dz_north[1:-1] = (z[:-2] - z[2:]) / (2 * MARS_RADIUS_M * dlat)
    dz_north[0] = (z[0] - z[1]) / (MARS_RADIUS_M * dlat)
    dz_north[-1] = (z[-2] - z[-1]) / (MARS_RADIUS_M * dlat)
    n = np.stack([-exaggeration * dz_east, -exaggeration * dz_north, np.ones_like(dz_east)], axis=-1)
    return n / np.linalg.norm(n, axis=-1, keepdims=True)


def encode(n: np.ndarray) -> np.ndarray:
    """Normals in [-1, 1] to RGB bytes, (n + 1) / 2 * 255 rounded."""
    return np.clip(np.floor((n + 1) / 2 * 255 + 0.5), 0, 255).astype(np.uint8)


def bin_mean(a: np.ndarray, rows: int, cols: int) -> np.ndarray:
    """Average a global equirectangular array onto rows x cols, ignoring NaN; empty cells take the row mean."""
    r = (np.arange(a.shape[0]) * rows) // a.shape[0]
    c = (np.arange(a.shape[1]) * cols) // a.shape[1]
    ok = np.isfinite(a)
    total = np.zeros((rows, cols))
    count = np.zeros((rows, cols))
    rr, cc = np.meshgrid(r, c, indexing="ij")
    np.add.at(total, (rr[ok], cc[ok]), a[ok])
    np.add.at(count, (rr[ok], cc[ok]), 1)
    with np.errstate(invalid="ignore"):
        out = total / count
    fill = np.nanmean(out, axis=1, keepdims=True)
    return np.where(np.isfinite(out), out, np.nan_to_num(fill))


def read_dem() -> np.ndarray:
    os.environ.setdefault("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", ".tif,.ovr")
    import warnings

    import rasterio

    warnings.filterwarnings("ignore", category=rasterio.errors.NotGeoreferencedWarning)
    with rasterio.open(f"/vsicurl/{URL}", overview_level=OVERVIEW_LEVEL) as src:
        dem = src.read(1).astype(float)
    dem[dem == NODATA] = np.nan
    return dem


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--width", type=int, default=4096, help="output width in pixels (256 to 8192; height is half)")
    ap.add_argument("--exaggeration", type=float, default=6.0, help="slope multiplier (0.1 to 50)")
    ap.add_argument("--out", type=Path, default=Path("web/public/textures/mars_normal.jpg"))
    args = ap.parse_args(argv)
    lo, hi = WIDTH_RANGE
    if not lo <= args.width <= hi or args.width % 2:
        sys.exit(f"--width must be an even number from {lo} to {hi}, got {args.width}")
    elo, ehi = EXAGGERATION_RANGE
    if not elo <= args.exaggeration <= ehi:
        sys.exit(f"--exaggeration must be between {elo} and {ehi}, got {args.exaggeration}")
    from PIL import Image

    z = bin_mean(read_dem(), args.width // 2, args.width)
    rgb = encode(normals(z, args.exaggeration))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    # JPEG at high quality: a PNG of this noise-rich map is five times larger for no visible gain
    Image.fromarray(rgb).save(args.out, **({"quality": 92} if args.out.suffix.lower() in {".jpg", ".jpeg"} else {}))
    print(f"{args.out}: {args.width} x {args.width // 2}, exaggeration {args.exaggeration}, "
          f"{args.out.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
