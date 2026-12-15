"""Build the explorer's colour basemap from the USGS Viking MDIM 2.1 colour mosaic.

The mosaic (Mars_Viking_MDIM21_ClrMosaic_global_232m.tif, 92160 x 46080, RGB, simple cylindrical from 180 W,
north up) is stored as single-row strips, so one row per output row is read over HTTP (about 640 MB for the
default 4608 x 2304) and each row is averaged in blocks of 20 pixels. The result is resized to --width and
written as a JPEG. Source: USGS Astrogeology, public domain.

Usage: python scripts/fetch_viking_color.py [--width 4096] [--out web/public/textures/mars_color.jpg]
Needs the optional extra: pip install -e ".[dem]" (rasterio) and Pillow.
"""
from __future__ import annotations

import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

URL = "https://asc-pds-services.s3.us-west-2.amazonaws.com/mosaic/Mars_Viking_MDIM21_ClrMosaic_global_232m.tif"
SOURCE_WIDTH = 92160
WIDTH_RANGE = (512, 8192)
BLOCK = 20  # source pixels averaged per sampled pixel: 92160 / 20 = 4608 columns


def block_mean(row: np.ndarray, block: int) -> np.ndarray:
    """Average a (bands, n) row in blocks of `block` columns -> (bands, n // block)."""
    bands, n = row.shape
    if n % block:
        raise ValueError(f"row length {n} is not a multiple of {block}")
    return row.reshape(bands, n // block, block).mean(axis=2)


def sample_rows(height: int, out_rows: int) -> list[int]:
    """Source row at the centre of each output row."""
    if not 0 < out_rows <= height:
        raise ValueError(f"need 0 < out_rows <= {height}, got {out_rows}")
    return [int((r + 0.5) * height / out_rows) for r in range(out_rows)]


def fetch(out_rows: int, workers: int = 16) -> np.ndarray:
    import rasterio
    from rasterio.windows import Window

    def read(rows: list[tuple[int, int]]) -> list[tuple[int, np.ndarray]]:
        with rasterio.open("/vsicurl/" + URL) as d:
            return [(r, block_mean(d.read(window=Window(0, s, d.width, 1))[:, 0, :].astype(np.float32), BLOCK))
                    for r, s in rows]

    with rasterio.Env(GDAL_HTTP_MAX_RETRY=4, GDAL_HTTP_RETRY_DELAY=1, GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"):
        with rasterio.open("/vsicurl/" + URL) as d:
            if d.width != SOURCE_WIDTH or d.count != 3:
                raise RuntimeError(f"unexpected mosaic layout: {d.width} x {d.height} x {d.count}")
            src = sample_rows(d.height, out_rows)
        pairs = list(enumerate(src))
        img = np.zeros((out_rows, SOURCE_WIDTH // BLOCK, 3), np.uint8)
        with ThreadPoolExecutor(workers) as ex:
            for part in ex.map(read, [pairs[i::workers] for i in range(workers)]):
                for r, v in part:
                    img[r] = np.clip(v.T.round(), 0, 255).astype(np.uint8)
    return img


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--width", type=int, default=4096, help="output width in pixels (512 to 8192; height is half)")
    ap.add_argument("--out", type=Path, default=Path("web/public/textures/mars_color.jpg"))
    args = ap.parse_args(argv)
    lo, hi = WIDTH_RANGE
    if not lo <= args.width <= hi or args.width % 2:
        sys.exit(f"--width must be an even number from {lo} to {hi}, got {args.width}")
    from PIL import Image

    img = fetch(SOURCE_WIDTH // BLOCK // 2)
    out = Image.fromarray(img).resize((args.width, args.width // 2), Image.LANCZOS)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.save(args.out, quality=86)
    print(f"{args.out}: {args.width} x {args.width // 2}, {args.out.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
