"""Thermal inertia on brain terrain against the rest of the same HiRISE image.

For each vetted image that has a classifier mask (Mars-Brain-Coral-Network, output/<image>_RED/
<image>_RED_classifier_mask.png: one pixel per 512 x 512 full-resolution pixels, mobilenet_128 at
rlevel 2), this script
  1. reads the image's PDS label (HiRISE RDR, equirectangular) and places every mask tile on the ground;
  2. keeps tiles that hold image data (the RDR thumbnail is zero outside the image);
  3. averages THEMIS quantitative thermal inertia (100 m, ASU mosaic) over each tile;
  4. compares the median over tiles the classifier marks as brain terrain with the median over the
     other tiles of the same image.
Same image means same latitude, season of the mosaic, host landform and processing, so the difference
measures the brain terrain against its own surroundings. The rejected images (people looked and found
no brain terrain) are the control: their flagged tiles are the classifier's mistakes, so a difference
there is what texture alone does.

Usage:
  python scripts/terrain_thermal.py data/sites/brain_terrain_sites.csv \
      --masks ../Mars-Brain-Coral-Network/output --out data/results/terrain_ti_inside_outside.csv
"""
from __future__ import annotations

import argparse
import csv
import io
import re
import sys
from pathlib import Path

import numpy as np

TILE_PX = 512  # full-resolution RDR pixels per classifier tile (128-pixel tiles at rlevel 2)
THEMIS_PPD = 593
MARGIN_DEG = 0.12  # THEMIS window beyond the image: room for the 2-6 km ring
FAR_RING_M = (2000.0, 6000.0)
PDS = "https://hirise-pds.lpl.arizona.edu/download/PDS"
LABEL_KEYS = ("CENTER_LATITUDE", "CENTER_LONGITUDE", "MAP_RESOLUTION", "MAP_SCALE", "LINE_PROJECTION_OFFSET",
              "SAMPLE_PROJECTION_OFFSET", "LINES", "LINE_SAMPLES", "MAXIMUM_LATITUDE", "MINIMUM_LATITUDE",
              "EASTERNMOST_LONGITUDE", "WESTERNMOST_LONGITUDE")
VETTING = ("yes", "maybe", "no", "candidate")


def parse_label(text: str) -> dict[str, float]:
    """The map-projection numbers of a HiRISE RDR label; only equirectangular RDRs are read."""
    if "EQUIRECTANGULAR" not in text:
        raise ValueError("only equirectangular RDRs are read (|lat| < 65)")
    out: dict[str, float] = {}
    for key in LABEL_KEYS:
        m = re.search(rf"^\s*{key}\s*=\s*([-+0-9.Ee]+)", text, re.MULTILINE)
        if not m:
            raise ValueError(f"label has no {key}")
        out[key] = float(m.group(1))
    return out


def pixel_latlon(lab: dict[str, float], line: np.ndarray, sample: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Planetocentric latitude and east longitude (0-360) at RDR pixel coordinates (0 = top / left edge)."""
    res = lab["MAP_RESOLUTION"]
    lat = (lab["LINE_PROJECTION_OFFSET"] - np.asarray(line, float)) / res
    lon = lab["CENTER_LONGITUDE"] + (np.asarray(sample, float) - lab["SAMPLE_PROJECTION_OFFSET"]) / (
        res * np.cos(np.radians(lab["CENTER_LATITUDE"])))
    return lat, lon % 360.0


def latlon_pixel(lab: dict[str, float], lat: np.ndarray, lon: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Inverse of pixel_latlon."""
    res = lab["MAP_RESOLUTION"]
    dlon = (np.asarray(lon, float) - lab["CENTER_LONGITUDE"] + 180.0) % 360.0 - 180.0
    line = lab["LINE_PROJECTION_OFFSET"] - np.asarray(lat, float) * res
    sample = lab["SAMPLE_PROJECTION_OFFSET"] + dlon * res * np.cos(np.radians(lab["CENTER_LATITUDE"]))
    return line, sample


def mask_shape(lab: dict[str, float]) -> tuple[int, int]:
    """Size of the classifier mask: 128-pixel windows, no overlap, over the image read at a quarter size."""
    rows = (int(np.ceil(lab["LINES"] / 4)) - 128) // 128 + 1
    cols = (int(np.ceil(lab["LINE_SAMPLES"] / 4)) - 128) // 128 + 1
    return rows, cols


def tile_centres(lab: dict[str, float], shape: tuple[int, int]) -> tuple[np.ndarray, np.ndarray]:
    i, j = np.mgrid[0:shape[0], 0:shape[1]]
    return pixel_latlon(lab, (i + 0.5) * TILE_PX, (j + 0.5) * TILE_PX)


def valid_tiles(thumb: np.ndarray, shape: tuple[int, int], min_fraction: float = 0.95) -> np.ndarray:
    """Tiles whose footprint in the thumbnail is at least min_fraction image data (pixel value above 8)."""
    h, w = thumb.shape
    data = thumb > 8
    out = np.zeros(shape, bool)
    for i in range(shape[0]):
        r0, r1 = int(i * h / shape[0]), max(int((i + 1) * h / shape[0]), int(i * h / shape[0]) + 1)
        for j in range(shape[1]):
            c0, c1 = int(j * w / shape[1]), max(int((j + 1) * w / shape[1]), int(j * w / shape[1]) + 1)
            out[i, j] = data[r0:r1, c0:c1].mean() >= min_fraction
    return out


def tile_means(lab: dict[str, float], shape: tuple[int, int], grid: np.ndarray, north: float,
               west: float, ppd: float) -> np.ndarray:
    """Mean of the map's valid pixels whose centres fall in each tile (NaN where none do)."""
    r, c = np.mgrid[0:grid.shape[0], 0:grid.shape[1]]
    lat = north - (r + 0.5) / ppd
    lon = west + (c + 0.5) / ppd
    line, sample = latlon_pixel(lab, lat, lon)
    ti, tj = np.floor(line / TILE_PX).astype(int), np.floor(sample / TILE_PX).astype(int)
    ok = (ti >= 0) & (ti < shape[0]) & (tj >= 0) & (tj < shape[1]) & np.isfinite(grid)
    flat = ti[ok] * shape[1] + tj[ok]
    n = np.bincount(flat, minlength=shape[0] * shape[1])
    s = np.bincount(flat, weights=grid[ok], minlength=shape[0] * shape[1])
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, s / np.maximum(n, 1), np.nan).reshape(shape)


def outside_distance_m(lab: dict[str, float], line: np.ndarray, sample: np.ndarray) -> np.ndarray:
    """Distance (m) from RDR pixel coordinates to the image's rectangle; 0 inside it."""
    dl = np.maximum(0.0, np.maximum(-np.asarray(line, float), np.asarray(line, float) - lab["LINES"]))
    ds = np.maximum(0.0, np.maximum(-np.asarray(sample, float), np.asarray(sample, float) - lab["LINE_SAMPLES"]))
    return np.hypot(dl, ds) * lab["MAP_SCALE"]


def far_ring(lab: dict[str, float], grid: np.ndarray, north: float, west: float, ppd: float,
             ring_m: tuple[float, float] = FAR_RING_M) -> tuple[float, int]:
    """Median of a map's valid pixels lying ring_m[0] to ring_m[1] outside the HiRISE image, and their count."""
    r, c = np.mgrid[0:grid.shape[0], 0:grid.shape[1]]
    line, sample = latlon_pixel(lab, north - (r + 0.5) / ppd, west + (c + 0.5) / ppd)
    d = outside_distance_m(lab, line, sample)
    v = grid[(d >= ring_m[0]) & (d <= ring_m[1]) & np.isfinite(grid)]
    return (float(np.median(v)) if v.size else float("nan")), int(v.size)


def inside_outside(ti: np.ndarray, brain: np.ndarray, valid: np.ndarray, min_tiles: int = 3) -> dict | None:
    """Median thermal inertia on brain-terrain tiles and on the image's other tiles; None if either is short."""
    use = valid & np.isfinite(ti)
    a, b = ti[use & brain], ti[use & ~brain]
    if a.size < min_tiles or b.size < min_tiles:
        return None
    return {"n_in": int(a.size), "n_out": int(b.size), "ti_in": float(np.median(a)), "ti_out": float(np.median(b))}


def shifted_control(ti: np.ndarray, brain: np.ndarray, valid: np.ndarray, n: int = 200, seed: int = 0,
                    min_tiles: int = 3) -> tuple[float, float, float]:
    """Median thermal inertia under the brain-terrain mask moved to random places in the same image.

    The mask is shifted circularly (rows and columns) so its size and clumping are kept; only tiles off the
    brain terrain and with data count. The median over the shifts is what a patch of the same shape reads
    anywhere else in the image; also its 2.5 and 97.5 percentiles over the shifts (NaN when no shift lands on
    enough tiles)."""
    rng = np.random.default_rng(seed)
    use = valid & np.isfinite(ti) & ~brain
    meds = []
    for _ in range(n):
        m = np.roll(brain, (int(rng.integers(brain.shape[0])), int(rng.integers(brain.shape[1]))), axis=(0, 1))
        v = ti[m & use]
        if v.size >= min_tiles:
            meds.append(np.median(v))
    if not meds:
        return float("nan"), float("nan"), float("nan")
    lo, mid, hi = np.percentile(meds, [2.5, 50, 97.5])
    return float(mid), float(lo), float(hi)


def signed_rank_p(d: np.ndarray) -> float:
    """Two-sided Wilcoxon signed-rank p-value (scipy)."""
    from scipy import stats

    return float(stats.wilcoxon(np.asarray(d, float)).pvalue)


def bootstrap_median(d: np.ndarray, n: int = 5000, seed: int = 0) -> tuple[float, float]:
    """68% interval of the median by resampling images."""
    rng = np.random.default_rng(seed)
    d = np.asarray(d, float)
    meds = np.median(d[rng.integers(0, d.size, (n, d.size))], axis=1)
    lo, hi = np.percentile(meds, [16, 84])
    return float(lo), float(hi)


def read_sites(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows or not {"name", "lat", "lon", "vetting"} <= set(rows[0]):
        raise SystemExit(f"{path}: needs columns name, lat, lon, vetting")
    for r in rows:
        if not -90 <= float(r["lat"]) <= 90:
            raise SystemExit(f"{path}: {r['name']} has a latitude out of range")
        if r["vetting"] not in VETTING:
            raise SystemExit(f"{path}: {r['name']} has vetting {r['vetting']!r}, expected one of {VETTING}")
    return rows


def rdr_dir(name: str) -> str:
    phase, orbit = name.split("_")[0], int(name.split("_")[1])
    lo = orbit // 100 * 100
    return f"{phase}/ORB_{lo:06d}_{lo + 99:06d}/{name}"


def cached(url: str, path: Path, byte_range: int | None = None) -> bytes:
    """A file kept in the cache after its first download; byte_range fetches only its first bytes."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from fetch_site_thermal import _get

    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        if byte_range is None:
            path.write_bytes(_get(url))
        else:
            import urllib.request

            req = urllib.request.Request(url, headers={"Range": f"bytes=0-{byte_range}"})
            with urllib.request.urlopen(req, timeout=180) as resp:
                path.write_bytes(resp.read())
    return path.read_bytes()


def themis_window(path: Path, west: float, south: float, east: float, north: float, w: int,
                  h: int) -> np.ndarray | None:
    """The THEMIS inertia window, cached at path; None when the map server fails or its answer is not an image."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import fetch_site_thermal

    if path.exists():
        return np.load(path).astype(float)
    try:
        grid = fetch_site_thermal.get_map("thm_ti_100m_32bit", west, south, east, north, w, h)
    except (ValueError, OSError):
        return None
    np.save(path, grid.astype(np.float32))
    return np.asarray(grid, float)


def measure(row: dict[str, str], masks: Path, cache: Path) -> dict | None:
    from PIL import Image

    name = row["name"]
    mfile = masks / f"{name}_RED" / f"{name}_RED_classifier_mask.png"
    if not mfile.exists():
        return None
    d = rdr_dir(name)
    try:
        lab = parse_label(cached(f"{PDS}/RDR/{d}/{name}_RED.LBL", cache / f"{name}_RED.LBL").decode("latin1"))
    except ValueError:
        return None
    brain = np.array(Image.open(mfile)) > 0
    if brain.shape != mask_shape(lab):
        raise SystemExit(f"{name}: mask {brain.shape} does not match the label's {mask_shape(lab)}")
    thumb = np.array(Image.open(io.BytesIO(cached(f"{PDS}/EXTRAS/RDR/{d}/{name}_RED.thumb.jpg",
                                                  cache / f"{name}_RED.thumb.jpg"))).convert("L"), float)
    valid = valid_tiles(thumb, brain.shape)
    north = lab["MAXIMUM_LATITUDE"] + MARGIN_DEG
    south = lab["MINIMUM_LATITUDE"] - MARGIN_DEG
    west = lab["WESTERNMOST_LONGITUDE"] - MARGIN_DEG
    east = lab["EASTERNMOST_LONGITUDE"] + MARGIN_DEG
    if east < west:
        east += 360.0
    w, h = int(round((east - west) * THEMIS_PPD)), int(round((north - south) * THEMIS_PPD))
    grid = themis_window(cache / f"{name}_themis_ti_m{MARGIN_DEG:g}.npy", west, south, east, north, w, h)
    if grid is None:
        print(f"{name}: the map server did not return a THEMIS window; skipped", file=sys.stderr)
        return None
    grid[grid <= 0] = np.nan
    ti = tile_means(lab, brain.shape, grid, north, west, w / (east - west))
    r = inside_outside(ti, brain, valid)
    if r is None:
        return None
    rnd = shifted_control(ti, brain, valid)
    far, n_far = far_ring(lab, grid, north, west, w / (east - west))
    return {"name": name, "lat": row["lat"], "lon": row["lon"], "vetting": row["vetting"],
            "scale_m": lab["MAP_SCALE"], "tiles_valid": int(valid.sum()), "brain_tiles": r["n_in"],
            "other_tiles": r["n_out"], "ti_brain": round(r["ti_in"], 1), "ti_other": round(r["ti_out"], 1),
            "ti_far_2_6km": round(far, 1), "far_px": n_far, "ti_random": round(rnd[0], 1),
            "ti_random_lo": round(rnd[1], 1), "ti_random_hi": round(rnd[2], 1),
            "difference": round(r["ti_in"] - r["ti_out"], 1)}


def append_row(path: Path, row: dict) -> None:
    """Append one measured row to a partial CSV (header written with the first row)."""
    new = not path.exists()
    with open(path, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(row))
        if new:
            w.writeheader()
        w.writerow(row)


def read_partial(path: Path) -> list[dict]:
    """Rows of a partial CSV, numbers as floats (names and labels as text); [] if there is none."""
    if not path.exists():
        return []
    text_keys = {"name", "vetting", "lat", "lon"}
    with open(path, newline="") as fh:
        return [{k: (v if k in text_keys else int(v) if v.lstrip("-").isdigit() else float(v)) for k, v in r.items()}
                for r in csv.DictReader(fh)]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sites", type=Path, help="CSV with name, lat, lon, vetting (yes, maybe, no, candidate)")
    ap.add_argument("--masks", type=Path, required=True, help="Mars-Brain-Coral-Network output/ folder")
    ap.add_argument("--cache", type=Path, default=Path("data/thermal_maps/hirise"))
    ap.add_argument("--out", type=Path, default=Path("data/results/terrain_ti_inside_outside.csv"))
    args = ap.parse_args()
    if not args.masks.is_dir():
        raise SystemExit(f"{args.masks} is not a folder")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    partial = args.out.with_suffix(".partial.csv")
    done_file = args.out.with_suffix(".done.txt")
    out = read_partial(partial)
    tried = set(done_file.read_text().split()) if done_file.exists() else set()
    rows = read_sites(args.sites)
    for k, row in enumerate(rows):
        if row["name"] in tried:
            continue
        r = measure(row, args.masks, args.cache)
        if r:
            out.append(r)
            append_row(partial, r)
        with open(done_file, "a") as fh:
            fh.write(row["name"] + "\n")
        if k % 20 == 0:
            print(f"{k}/{len(rows)}: {len(out)} measured", flush=True)
    if not out:
        raise SystemExit("no site could be measured (no mask, under 3 valid tiles with a THEMIS value on either "
                         "side, or no THEMIS window)")
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    partial.unlink(missing_ok=True)
    done_file.unlink(missing_ok=True)
    for v in VETTING:
        d = np.array([r["difference"] for r in out if r["vetting"] == v])
        if d.size >= 5:
            lo, hi = bootstrap_median(d)
            print(f"{v}: n={d.size} median brain - other {np.median(d):+.1f} [{lo:+.1f}, {hi:+.1f}] "
                  f"p={signed_rank_p(d):.3g}")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    sys.exit(main())
