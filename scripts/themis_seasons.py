"""Night-time brightness temperature of brain terrain against the rest of its HiRISE image, through the year.

The test that one inertia map cannot make (docs/SITES.md): ice a few centimetres under brain terrain
changes how its night temperature relative to the surroundings moves through the seasons, while a
finer surface shifts it by about the same fraction all year.

For each vetted image with a classifier mask (as scripts/terrain_thermal.py), this script
  1. finds every THEMIS projected brightness temperature image (IRPBT, band 9, 12.6 um, 100 m) that
     covers the site, through the PDS Geosciences ODE search;
  2. reads only the rows over the HiRISE image (HTTP range requests to ASU's PDS archive);
  3. assigns each THEMIS pixel to a classifier tile and averages the temperature over brain-terrain
     tiles and over the image's other tiles;
  4. writes one row per site and THEMIS image: Ls, local time, both means and their difference.

Usage:
  python scripts/themis_seasons.py data/sites/brain_terrain_sites.csv \
      --masks ../Mars-Brain-Coral-Network/output --out data/results/themis_seasons.csv
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from terrain_thermal import (  # noqa: E402
    FAR_RING_M,
    PDS,
    TILE_PX,
    cached,
    latlon_pixel,
    mask_shape,
    outside_distance_m,
    parse_label,
    rdr_dir,
    valid_tiles,
)

ODE = ("https://oderest.rsl.wustl.edu/live2/?query=product&results=m&output=JSON&target=mars&ihid=ODY"
       "&iid=THEMIS&pt=IRPBT2")
MIN_INCIDENCE = 95.0  # night: sun at least 5 degrees below the horizon, ground cooling, not heated
MAX_DAY_INCIDENCE = 75.0  # day (--day): sun at least 15 degrees up
MARGIN_DEG = 0.01
_KEYS = ("RECORD_BYTES", "LINES", "LINE_SAMPLES", "CENTER_LONGITUDE", "MAP_RESOLUTION", "LINE_PROJECTION_OFFSET",
         "SAMPLE_PROJECTION_OFFSET", "LOCAL_TIME", "SOLAR_LONGITUDE")


def parse_themis_label(text: str) -> dict[str, float]:
    """Numbers needed from a THEMIS IRPBT label (sinusoidal projection, 32-bit little-endian reals)."""
    if "SINUSOIDAL" not in text:
        raise ValueError("only sinusoidal THEMIS projections are read")
    if not re.search(r"SAMPLE_TYPE\s*=\s*PC_REAL", text) or not re.search(r"SAMPLE_BITS\s*=\s*32", text):
        raise ValueError("expected 32-bit PC_REAL samples")
    out: dict[str, float] = {}
    for key in _KEYS:
        m = re.search(rf"^\s*{key}\s*=\s*([-+0-9.Ee]+)", text, re.MULTILINE)
        if not m:
            raise ValueError(f"label has no {key}")
        out[key] = float(m.group(1))
    m = re.search(r"^\^IMAGE\s*=\s*(\d+)", text, re.MULTILINE)
    if not m:
        raise ValueError("label has no ^IMAGE pointer")
    out["image_offset"] = (int(m.group(1)) - 1) * out["RECORD_BYTES"]
    return out


def themis_latlon(lab: dict[str, float], line: np.ndarray, sample: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Latitude and east longitude at THEMIS pixel coordinates (0 = top / left edge)."""
    res = lab["MAP_RESOLUTION"]
    lat = (lab["LINE_PROJECTION_OFFSET"] - np.asarray(line, float)) / res
    lon = lab["CENTER_LONGITUDE"] + (np.asarray(sample, float) - lab["SAMPLE_PROJECTION_OFFSET"]) / (
        res * np.cos(np.radians(lat)))
    return lat, lon % 360.0


def lines_for(lab: dict[str, float], south: float, north: float) -> tuple[int, int] | None:
    """First and last line (inclusive) covering a latitude range, or None if the image misses it."""
    res = lab["MAP_RESOLUTION"]
    l0 = int(np.floor(lab["LINE_PROJECTION_OFFSET"] - north * res))
    l1 = int(np.ceil(lab["LINE_PROJECTION_OFFSET"] - south * res))
    l0, l1 = max(l0, 0), min(l1, int(lab["LINES"]) - 1)
    return (l0, l1) if l1 > l0 else None


def contrast(bt: np.ndarray, tile: np.ndarray, brain: np.ndarray, valid: np.ndarray, min_px: int = 5) -> dict | None:
    """Mean temperature of pixels on brain-terrain tiles and on the image's other tiles.

    ``tile`` holds each pixel's flat tile index (-1 off the image); ``brain`` and ``valid`` are flat per tile."""
    ok = (tile >= 0) & np.isfinite(bt)
    t = np.where(ok, tile, 0)
    good = ok & valid[t]
    on, off = good & brain[t], good & ~brain[t]
    if on.sum() < min_px or off.sum() < min_px:
        return None
    return {"t_brain": float(bt[on].mean()), "t_other": float(bt[off].mean()),
            "px_brain": int(on.sum()), "px_other": int(off.sum())}


def shifted_contrast(bt: np.ndarray, tile: np.ndarray, brain: np.ndarray, valid: np.ndarray, n: int = 200,
                     seed: int = 0, min_px: int = 5) -> tuple[float, float, float]:
    """The brain-terrain mask (2-D, tiles) moved circularly to random places in the HiRISE image: median and
    2.5-97.5% range over the moves of (mean temperature under the moved mask, off brain terrain) minus (mean
    over the other tiles). What the same patch shape reads anywhere else in the image."""
    rng = np.random.default_rng(seed)
    flat = brain.ravel()
    ok = (tile >= 0) & np.isfinite(bt)
    t = np.where(ok, tile, 0)
    good = ok & valid[t] & ~flat[t]
    base = bt[good].mean() if good.any() else np.nan
    vals = []
    for _ in range(n):
        m = np.roll(brain, (int(rng.integers(brain.shape[0])), int(rng.integers(brain.shape[1]))), axis=(0, 1)).ravel()
        on = good & m[t]
        if on.sum() >= min_px:
            vals.append(bt[on].mean() - base)
    if not vals:
        return float("nan"), float("nan"), float("nan")
    lo, mid, hi = np.percentile(vals, [2.5, 50, 97.5])
    return float(mid), float(lo), float(hi)


def read_sites(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows or not {"name", "lat", "lon", "vetting"} <= set(rows[0]):
        raise SystemExit(f"{path}: needs columns name, lat, lon, vetting")
    for r in rows:
        if not -90 <= float(r["lat"]) <= 90:
            raise SystemExit(f"{path}: {r['name']} has a latitude out of range")
    return rows


def _fetch(url: str, headers: dict | None = None, tries: int = 4) -> bytes:
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=headers or {})
            with urllib.request.urlopen(req, timeout=180) as resp:
                return resp.read()
        except OSError as err:
            if k == tries - 1:
                raise
            print(f"retry after {err}", flush=True)
            time.sleep(5 * (k + 1))
    raise RuntimeError("unreachable")


def night_images(lat: float, lon: float, cache: Path, day: bool = False) -> list[dict]:
    """THEMIS IRPBT images over a point with the sun at least 5 degrees below the horizon, or with day=True at
    least 15 degrees above it (ODE search, cached)."""
    f = cache / f"ode_{lat:.4f}_{lon:.4f}.json"
    if not f.exists():
        f.parent.mkdir(parents=True, exist_ok=True)
        lon = lon % 360.0
        url = (f"{ODE}&westlon={lon - 0.02:.4f}&eastlon={lon + 0.02:.4f}&minlat={lat - 0.02:.4f}"
               f"&maxlat={lat + 0.02:.4f}&limit=1000")
        f.write_bytes(_fetch(url))
    res = json.loads(f.read_text())["ODEResults"]
    ps = res.get("Products") or {}
    ps = ps.get("Product", []) if isinstance(ps, dict) else []
    ps = ps if isinstance(ps, list) else [ps]
    out = []
    for p in ps:
        inc = float(p.get("Incidence_angle") or 0)
        if (inc <= MAX_DAY_INCIDENCE) if day else (inc >= MIN_INCIDENCE):
            out.append({"id": p["LabelURL"].rsplit("/", 1)[-1].split(".")[0].upper(), "url": p["LabelURL"],
                        "ls": float(p["Solar_longitude"]), "local_time": float(p["Solar_time"]),
                        "incidence": float(p["Incidence_angle"])})
    return out


def measure_image(img: dict, hlab: dict[str, float], brain: np.ndarray, valid: np.ndarray, cache: Path,
                  shift: tuple[float, float] = (0.0, 0.0), controls: bool = True) -> dict | None:
    """Brain terrain against the rest of the HiRISE image in one THEMIS image.

    ``shift`` moves the THEMIS pixels by (lines, samples) before they are matched to HiRISE tiles: the
    registration test of scripts/themis_registration.py."""
    lab = parse_themis_label(cached(img["url"], cache / f"{img['id']}.lbl", byte_range=16383).decode("latin1"))
    span = lines_for(lab, hlab["MINIMUM_LATITUDE"] - MARGIN_DEG, hlab["MAXIMUM_LATITUDE"] + MARGIN_DEG)
    if span is None:
        return None
    l0, l1 = span
    rec = int(lab["RECORD_BYTES"])
    rows_file = cache / f"{img['id']}_{l0}_{l1}.npy"
    if rows_file.exists():
        bt = np.load(rows_file)
    else:
        start = int(lab["image_offset"]) + l0 * rec
        raw = _fetch(img["url"], {"Range": f"bytes={start}-{start + (l1 - l0 + 1) * rec - 1}"})
        bt = np.frombuffer(raw, "<f4").reshape(l1 - l0 + 1, int(lab["LINE_SAMPLES"])).copy()
        np.save(rows_file, bt)
    bt = bt.astype(float)
    bt[bt <= 0] = np.nan
    ll, ss = np.mgrid[l0:l1 + 1, 0:bt.shape[1]]
    lat, lon = themis_latlon(lab, ll + 0.5 + shift[0], ss + 0.5 + shift[1])
    hl, hs = latlon_pixel(hlab, lat, lon)
    ti, tj = np.floor(hl / TILE_PX).astype(int), np.floor(hs / TILE_PX).astype(int)
    inside = (ti >= 0) & (ti < brain.shape[0]) & (tj >= 0) & (tj < brain.shape[1])
    tile = np.where(inside, ti * brain.shape[1] + tj, -1)
    c = contrast(bt, tile, brain.ravel(), valid.ravel())
    if c is not None:
        dist = outside_distance_m(hlab, hl, hs)
        far = (dist >= FAR_RING_M[0]) & (dist <= FAR_RING_M[1]) & (hl >= 0) & (hl <= hlab["LINES"]) & np.isfinite(bt)
        c["t_far"] = float(bt[far].mean()) if far.sum() >= 5 else float("nan")
        c["px_far"] = int(far.sum())
    if c is not None and controls:
        c["random"], c["random_lo"], c["random_hi"] = shifted_contrast(bt, tile, brain, valid.ravel())
    return c


def main() -> None:
    from PIL import Image

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sites", type=Path)
    ap.add_argument("--masks", type=Path, required=True, help="Mars-Brain-Coral-Network output/ folder")
    ap.add_argument("--cache", type=Path, default=Path("data/thermal_maps/themis"))
    ap.add_argument("--hirise-cache", type=Path, default=Path("data/thermal_maps/hirise"))
    ap.add_argument("--out", type=Path, default=None, help="default data/results/themis_seasons.csv "
                    "(themis_days.csv with --day)")
    ap.add_argument("--day", action="store_true", help="day images (sun 15 degrees or more up) instead of night")
    args = ap.parse_args()
    if args.out is None:
        args.out = Path("data/results/themis_days.csv" if args.day else "data/results/themis_seasons.csv")
    if not args.masks.is_dir():
        raise SystemExit(f"{args.masks} is not a folder")
    rows = read_sites(args.sites)
    out = []
    for k, r in enumerate(rows):
        name = r["name"]
        mfile = args.masks / f"{name}_RED" / f"{name}_RED_classifier_mask.png"
        if not mfile.exists():
            continue
        d = rdr_dir(name)
        try:
            hlab = parse_label(cached(f"{PDS}/RDR/{d}/{name}_RED.LBL",
                                      args.hirise_cache / f"{name}_RED.LBL").decode("latin1"))
        except ValueError:
            continue
        brain = np.array(Image.open(mfile)) > 0
        if brain.shape != mask_shape(hlab):
            continue
        jpg = cached(f"{PDS}/EXTRAS/RDR/{d}/{name}_RED.thumb.jpg", args.hirise_cache / f"{name}_RED.thumb.jpg")
        thumb = np.array(Image.open(io.BytesIO(jpg)).convert("L"), float)
        valid = valid_tiles(thumb, brain.shape)
        for img in night_images(float(r["lat"]), float(r["lon"]), args.cache, day=args.day):
            try:
                c = measure_image(img, hlab, brain, valid, args.cache)
            except (OSError, ValueError) as err:
                print(f"{name} {img['id']}: {err}", flush=True)
                continue
            if c:
                out.append({"name": name, "lat": r["lat"], "lon": r["lon"], "vetting": r["vetting"],
                            "themis": img["id"], "ls": round(img["ls"], 2), "local_time": round(img["local_time"], 3),
                            "incidence": img["incidence"],
                            "t_brain": round(c["t_brain"], 3), "t_other": round(c["t_other"], 3),
                            "difference": round(c["t_brain"] - c["t_other"], 3),
                            "random": round(c["random"], 3), "random_lo": round(c["random_lo"], 3),
                            "random_hi": round(c["random_hi"], 3), "t_far_2_6km_ew": round(c["t_far"], 3),
                            "px_far": c["px_far"], "px_brain": c["px_brain"],
                            "px_other": c["px_other"]})
        print(f"{k}/{len(rows)} {name}: {len(out)} rows", flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"wrote {args.out}: {len(out)} rows")


if __name__ == "__main__":
    sys.exit(main())
