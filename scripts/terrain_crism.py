"""CRISM composition on brain terrain against the rest of the same HiRISE image.

The same design as scripts/terrain_thermal.py, with CRISM's spectral summary parameters in place of
thermal inertia. For each vetted HiRISE image with a classifier mask that a CRISM MTRDR covers
(map-projected, TER-corrected targeted observation at 18 or 36 m a pixel; Seelos et al. 2016), this script
  1. finds the MTRDRs that meet the HiRISE footprint (PDS ODE REST; `coverage`);
  2. reads the chosen summary parameters from the MTRDR's refined summary cube (SR: Viviano-Beck et al.
     2014 parameters after the MTRDR's noise remediation) by HTTP range, one band at a time;
  3. averages each parameter over every 512 x 512 HiRISE classifier tile (about 128 m, some 50 CRISM pixels);
  4. compares the median over brain terrain tiles with the median over the image's other tiles, and with
     the brain terrain mask moved to random places in the same image (the null of terrain_thermal.py).
The rejected images (people looked and found none) are the control: what their flagged tiles show is what
texture alone does. A difference that brain terrain shows and the rejected images do not is the result.

Parameters (Viviano-Beck et al. 2014, Table 2; CRISM DPSIS): R770 albedo; BD1900_2 and BD1900R2 the 1.9 um
H2O band (hydrated minerals, adsorbed water; also weakly H2O ice); BD1500_2 H2O ice; BD1435 CO2 ice;
D2300 and BD2290 Fe/Mg-OH (phyllosilicates); BD2210_2 Al-OH; SINDEX2 and BD2100_2 sulfates;
OLINDEX3, LCPINDEX2, HCPINDEX2 mafic minerals. `BD1900R2_resid` is BD1900R2 with its linear dependence
on R770 across the image's tiles taken out (dust carries adsorbed water and follows brightness).

Usage:
  python scripts/terrain_crism.py coverage data/sites/brain_terrain_sites.csv --out data/results/crism_coverage.csv
  python scripts/terrain_crism.py measure data/results/crism_coverage.csv \
      --masks ../Mars-Brain-Coral-Network/output --out data/results/terrain_crism_inside_outside.csv
  python scripts/terrain_crism.py check <MTRDR IF label URL>    # BD1900_2 recomputed from the I/F cube
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from collections.abc import Callable
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from terrain_thermal import (  # noqa: E402
    PDS,
    TILE_PX,
    bootstrap_median,
    cached,
    latlon_pixel,
    mask_shape,
    parse_label,
    pixel_latlon,
    rdr_dir,
    signed_rank_p,
    valid_tiles,
)

ODE = "https://oderest.rsl.wustl.edu/live2/"
NULL = 65535.0
MIN_COVER = 0.4  # share of a tile's expected CRISM pixels it needs (about 50 at 18 m, 12 at 36 m in a 128 m tile)
MIN_SHARE = 0.10  # share of the HiRISE footprint an MTRDR must cover
VETTING = ("yes", "maybe", "no")
MARS_RADIUS_M = 3387887.7  # the MTRDR projection sphere (label A_AXIS_RADIUS)
PARAMS = [
    "R770",
    "BD1900_2",
    "BD1900R2",
    "BD1500_2",
    "BD1435",
    "D2300",
    "BD2290",
    "BD2210_2",
    "SINDEX2",
    "BD2100_2",
    "OLINDEX3",
    "LCPINDEX2",
    "HCPINDEX2",
]
tile_latlon = pixel_latlon


# ---------------------------------------------------------------- reading MTRDR products


def parse_mtrdr_label(text: str) -> dict:
    """Projection numbers, image size and band names of an MTRDR PDS3 label (equirectangular only)."""
    if "EQUIRECTANGULAR" not in text:
        raise ValueError("only equirectangular MTRDRs are read")
    out: dict = {}
    for key in (
        "CENTER_LATITUDE",
        "CENTER_LONGITUDE",
        "MAP_RESOLUTION",
        "LINE_PROJECTION_OFFSET",
        "SAMPLE_PROJECTION_OFFSET",
        "MINIMUM_LATITUDE",
        "MAXIMUM_LATITUDE",
        "WESTERNMOST_LONGITUDE",
        "EASTERNMOST_LONGITUDE",
    ):
        m = re.search(rf"^\s*{key}\s*=\s*([-+0-9.Ee]+)", text, re.MULTILINE)
        if not m:
            raise ValueError(f"label has no {key}")
        out[key] = float(m.group(1))
    objs = list(re.finditer(r"^\s*OBJECT\s*=\s*IMAGE\s*$", text, re.MULTILINE))
    img = text[objs[-1].start() :] if objs else text
    for key in ("LINES", "LINE_SAMPLES", "BANDS"):
        m = re.search(rf"^\s*{key}\s*=\s*(\d+)", img, re.MULTILINE)
        if not m:
            raise ValueError(f"label has no {key}")
        out[key] = int(m.group(1))
    if not re.search(r"BAND_STORAGE_TYPE\s*=\s*BAND_SEQUENTIAL", img) or "PC_REAL" not in img:
        raise ValueError("expected band-sequential little-endian 32-bit floats")
    m = re.search(r"BAND_NAME\s*=\s*\((.*?)\)", img, re.DOTALL)
    out["bands"] = re.findall(r'"([^"]+)"', m.group(1)) if m else []
    return out


def mtrdr_latlon(lab: dict, line: np.ndarray, sample: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Planetocentric latitude and east longitude (0-360) at MTRDR pixel coordinates (0 = top / left edge)."""
    return pixel_latlon(lab, line, sample)


def read_band(fetch: Callable[..., bytes], band: int, lines: int, samples: int) -> np.ndarray:
    """One plane of a band-sequential float32 cube; `fetch(start, stop)` returns bytes [start, stop) or, called
    with no arguments, the whole file."""
    n = lines * samples * 4
    start = band * n
    try:
        raw = fetch(start, start + n)
    except TypeError:
        raw = fetch()[start : start + n]
    return np.frombuffer(raw, dtype="<f4", count=lines * samples).reshape(lines, samples)


def clean(a: np.ndarray) -> np.ndarray:
    """CRISM's null (65535) and non-finite values as NaN."""
    a = np.array(a, dtype=float)
    a[~np.isfinite(a) | (a >= NULL - 1)] = np.nan
    return a


def http_range(url: str) -> Callable[[int, int], bytes]:
    def fetch(start: int, stop: int) -> bytes:
        req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{stop - 1}"})
        for k in range(5):
            try:
                with urllib.request.urlopen(req, timeout=300) as r:
                    data = r.read()
                if len(data) != stop - start:
                    raise OSError(f"short read {len(data)} of {stop - start}")
                return data
            except OSError as err:
                if k == 4:
                    raise
                print(f"retry after {err}", flush=True)
                time.sleep(5 * (k + 1))
        raise RuntimeError("unreachable")

    return fetch


def get_text(url: str) -> str:
    for k in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read().decode("latin1")
        except OSError:
            if k == 4:
                raise
            time.sleep(5 * (k + 1))
    raise RuntimeError("unreachable")


# ---------------------------------------------------------------- band depths (for the independent check)


def _kernel(wl: np.ndarray, spec: np.ndarray, centre: float, width: int) -> tuple[float, np.ndarray]:
    """Median over the `width` channels nearest `centre` (Viviano-Beck et al. 2014 kernels) and their mean
    wavelength."""
    idx = np.sort(np.argsort(np.abs(wl - centre))[:width])
    return float(np.mean(wl[idx])), np.nanmedian(spec[idx], axis=0)


def bd1900_2(wl: np.ndarray, spec: np.ndarray) -> np.ndarray:
    """BD1900_2 = 0.5 (1 - R1930/RC1930) + 0.5 (1 - R1985/RC1985), continuum through R1850 and R2067, all
    kernels 5 channels wide (Viviano-Beck et al. 2014). `spec` has wavelength on axis 0."""
    wa, a = _kernel(wl, spec, 1850, 5)
    wb, b = _kernel(wl, spec, 2067, 5)
    out = 0.0
    for c in (1930, 1985):
        wc, r = _kernel(wl, spec, c, 5)
        rc = a + (b - a) * (wc - wa) / (wb - wa)
        out = out + 0.5 * (1 - r / rc)
    return np.asarray(out)


# ---------------------------------------------------------------- tiles and statistics


def tile_means_latlon(
    lab: dict, shape: tuple[int, int], lat: np.ndarray, lon: np.ndarray, vals: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Mean of finite values whose positions fall in each HiRISE classifier tile, and their count."""
    line, sample = latlon_pixel(lab, lat, lon)
    ti, tj = np.floor(line / TILE_PX).astype(int), np.floor(sample / TILE_PX).astype(int)
    ok = (ti >= 0) & (ti < shape[0]) & (tj >= 0) & (tj < shape[1]) & np.isfinite(vals)
    flat = ti[ok] * shape[1] + tj[ok]
    size = shape[0] * shape[1]
    n = np.bincount(flat, minlength=size)
    s = np.bincount(flat, weights=vals[ok], minlength=size)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, s / np.maximum(n, 1), np.nan).reshape(shape), n.reshape(shape)


def inside_around(v: np.ndarray, brain: np.ndarray, valid: np.ndarray, min_tiles: int = 3) -> dict | None:
    use = valid & np.isfinite(v)
    a, b = v[use & brain], v[use & ~brain]
    if a.size < min_tiles or b.size < min_tiles:
        return None
    return {"n_in": int(a.size), "n_out": int(b.size), "inside": float(np.median(a)), "around": float(np.median(b))}


def moved_mask(
    v: np.ndarray, brain: np.ndarray, valid: np.ndarray, n: int = 200, seed: int = 0, min_tiles: int = 3
) -> tuple[float, float, float]:
    """2.5, 50 and 97.5 percentiles of the median under the mask moved circularly to off-terrain tiles."""
    rng = np.random.default_rng(seed)
    use = valid & np.isfinite(v) & ~brain
    meds = []
    for _ in range(n):
        m = np.roll(brain, (int(rng.integers(brain.shape[0])), int(rng.integers(brain.shape[1]))), axis=(0, 1))
        x = v[m & use]
        if x.size >= min_tiles:
            meds.append(np.median(x))
    if not meds:
        return float("nan"), float("nan"), float("nan")
    lo, mid, hi = np.percentile(meds, [2.5, 50, 97.5])
    return float(lo), float(mid), float(hi)


def albedo_residual(v: np.ndarray, r770: np.ndarray, valid: np.ndarray) -> np.ndarray:
    """`v` minus its least-squares line in R770 over the image's valid tiles (NaN elsewhere)."""
    use = valid & np.isfinite(v) & np.isfinite(r770)
    out = np.full(v.shape, np.nan)
    if use.sum() < 5:
        return out
    k, c = np.polyfit(r770[use], v[use], 1)
    out[use] = v[use] - (k * r770[use] + c)
    return out


# ---------------------------------------------------------------- coverage (PDS ODE)


def ode(**params: str) -> list[dict]:
    q = {"query": "product", "results": "m", "output": "JSON", "target": "mars"}
    q.update(params)
    url = ODE + "?" + urllib.parse.urlencode(q)
    d = json.loads(get_text(url))
    prods = d.get("ODEResults", {}).get("Products", {})
    if not prods or isinstance(prods, str):
        return []
    p = prods["Product"]
    return p if isinstance(p, list) else [p]


def coverage_rows(row: dict) -> list[dict]:
    from shapely import wkt

    name = row["name"]
    hi = ode(ihid="MRO", iid="HIRISE", pt="RDRV11", pdsid=f"{name}_RED")
    if not hi:
        return []
    foot = wkt.loads(hi[0]["Footprint_C0_geometry"])
    w, s, e, n = foot.bounds
    out = []
    for p in ode(
        ihid="MRO", iid="CRISM", pt="MTRDR", minlat=f"{s}", maxlat=f"{n}", westlon=f"{w}", eastlon=f"{e}", limit="200"
    ):
        share = foot.intersection(wkt.loads(p["Footprint_C0_geometry"])).area / foot.area
        if share < MIN_SHARE:
            continue
        out.append(
            {
                "image_id": name,
                "lat": row["lat"],
                "lon": row["lon"],
                "vetting": row["vetting"],
                "pt": "MTRDR",
                "product": p["Product_name"].removesuffix(".img"),
                "obs_type": p.get("Observation_type", ""),
                "ls": p.get("Solar_longitude", ""),
                "incidence": p.get("Incidence_angle", ""),
                "map_scale_m": p.get("Map_scale", ""),
                "share_of_hirise": round(share, 3),
                "label_url": p.get("LabelURL", ""),
            }
        )
    return out


def read_sites(path: Path) -> list[dict]:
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


def read_coverage(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    need = {"image_id", "lat", "vetting", "product", "share_of_hirise", "label_url"}
    if not rows or not need <= set(rows[0]):
        raise SystemExit(f"{path}: needs columns {sorted(need)} (run the coverage step)")
    for r in rows:
        if not -90 <= float(r["lat"]) <= 90:
            raise SystemExit(f"{path}: {r['image_id']} has a latitude out of range")
        if r["vetting"] not in VETTING:
            raise SystemExit(f"{path}: {r['image_id']} has vetting {r['vetting']!r}, expected one of {VETTING}")
    return rows


# ---------------------------------------------------------------- measuring one image


def sr_url(if_label_url: str) -> str:
    """The refined summary-parameter cube (SR) beside an MTRDR I/F label."""
    return re.sub(r"_if(\d+\w)_mtr3\.(xml|lbl)$", r"_sr\1_mtr3.img", if_label_url)


def load_params(label_url: str, cache: Path) -> tuple[dict, dict[str, np.ndarray]]:
    img_url = sr_url(label_url)
    base = img_url.rsplit("/", 1)[1].removesuffix(".img")
    lab_text = cached(img_url[:-4] + ".lbl", cache / f"{base}.lbl").decode("latin1")
    lab = parse_mtrdr_label(lab_text)
    out = {}
    fetch = http_range(img_url)
    for p in PARAMS:
        f = cache / f"{base}_{p}.npy"
        if not f.exists():
            b = read_band(fetch, lab["bands"].index(p), lab["LINES"], lab["LINE_SAMPLES"])
            np.save(f, b.astype(np.float32))
        out[p] = clean(np.load(f))
    f = cache / f"{base}_BD1900_2_if.npy"
    if not f.exists():
        np.save(f, bd1900_2_from_if(label_url).astype(np.float32))
    out["BD1900_2_if"] = clean(np.load(f))
    return lab, out


def bd1900_2_from_if(if_label_url: str) -> np.ndarray:
    """BD1900_2 computed here from the MTRDR I/F cube (Viviano-Beck et al. 2014 formula), for every pixel."""
    stem = re.sub(r"\.(xml|lbl)$", "", if_label_url)
    lab = parse_mtrdr_label(get_text(stem + ".lbl"))
    wv = re.sub(r"_if(\d+\w)_mtr3$", r"_wv\1_mtr3.tab", stem)
    wl = np.array([float(line.split(",")[2]) for line in get_text(wv).splitlines() if line.strip()])
    need = sorted({int(i) for c in (1850, 1930, 1985, 2067) for i in np.argsort(np.abs(wl - c))[:5]})
    fetch = http_range(stem + ".img")
    cube = np.stack([clean(read_band(fetch, b, lab["LINES"], lab["LINE_SAMPLES"])) for b in need])
    with np.errstate(invalid="ignore", divide="ignore"):
        return bd1900_2(wl[need], cube)


def measure(cov: dict, masks: Path, cache: Path) -> list[dict]:
    from PIL import Image

    name = cov["image_id"]
    mfile = masks / f"{name}_RED" / f"{name}_RED_classifier_mask.png"
    if not mfile.exists():
        return []
    d = rdr_dir(name)
    try:
        hlab = parse_label(cached(f"{PDS}/RDR/{d}/{name}_RED.LBL", cache / f"{name}_RED.LBL").decode("latin1"))
    except ValueError:
        return []
    brain = np.array(Image.open(mfile)) > 0
    if brain.shape != mask_shape(hlab):
        raise SystemExit(f"{name}: mask {brain.shape} does not match the label's {mask_shape(hlab)}")
    thumb = np.array(
        Image.open(
            io.BytesIO(cached(f"{PDS}/EXTRAS/RDR/{d}/{name}_RED.thumb.jpg", cache / f"{name}_RED.thumb.jpg"))
        ).convert("L"),
        float,
    )
    lab, params = load_params(cov["label_url"], cache)
    r, c = np.mgrid[0 : lab["LINES"], 0 : lab["LINE_SAMPLES"]]
    lat, lon = mtrdr_latlon(lab, r.ravel() + 0.5, c.ravel() + 0.5)
    tiles = {}
    count = None
    for p, a in params.items():
        tiles[p], n = tile_means_latlon(hlab, brain.shape, lat, lon, a.ravel())
        count = n if count is None else np.minimum(count, n)
    valid = valid_tiles(thumb, brain.shape) & (count >= MIN_COVER * expected_pixels(hlab, lab))
    tiles["BD1900R2_resid"] = albedo_residual(tiles["BD1900R2"], tiles["R770"], valid)
    out = []
    for p, v in tiles.items():
        s = inside_around(v, brain, valid)
        if s is None:
            continue
        lo, mid, hi = moved_mask(v, brain, valid)
        out.append(
            {
                "name": name,
                "lat": cov["lat"],
                "lon": cov["lon"],
                "vetting": cov["vetting"],
                "product": cov["product"],
                "ls": cov.get("ls", ""),
                "incidence": cov.get("incidence", ""),
                "share_of_hirise": cov["share_of_hirise"],
                "factor": p,
                "brain_tiles": s["n_in"],
                "other_tiles": s["n_out"],
                "inside": f"{s['inside']:.6g}",
                "around": f"{s['around']:.6g}",
                "random": f"{mid:.6g}",
                "random_lo": f"{lo:.6g}",
                "random_hi": f"{hi:.6g}",
                "difference": f"{s['inside'] - s['around']:.6g}",
            }
        )
    return out


def expected_pixels(hirise_lab: dict, mtrdr_lab: dict) -> float:
    """CRISM pixels in one classifier tile: (tile side / CRISM pixel side) squared."""
    tile_m = TILE_PX * hirise_lab["MAP_SCALE"]
    crism_m = np.radians(1.0 / mtrdr_lab["MAP_RESOLUTION"]) * MARS_RADIUS_M
    return (tile_m / crism_m) ** 2


def pick_products(rows: list[dict]) -> list[dict]:
    """One MTRDR per HiRISE image: the one covering most of it."""
    best: dict[str, dict] = {}
    for r in rows:
        if r["image_id"] not in best or float(r["share_of_hirise"]) > float(best[r["image_id"]]["share_of_hirise"]):
            best[r["image_id"]] = r
    return list(best.values())


def summarize(rows: list[dict]) -> None:
    for p in PARAMS + ["BD1900_2_if", "BD1900R2_resid"]:
        for v in VETTING:
            sel = [r for r in rows if r["factor"] == p and r["vetting"] == v]
            if len(sel) < 3:
                continue
            d = np.array([float(r["difference"]) for r in sel])
            below = sum(float(r["inside"]) < float(r["random_lo"]) for r in sel)
            above = sum(float(r["inside"]) > float(r["random_hi"]) for r in sel)
            lo, hi = bootstrap_median(d)
            p_txt = f"p={signed_rank_p(d):.2g}" if d.size >= 5 and np.any(d != 0) else "p=n/a"
            print(
                f"{p:15s} {v:5s} n={d.size:2d} median inside-around {np.median(d):+.2e} [{lo:+.2e}, {hi:+.2e}] "
                f"{p_txt}  below/above moved-mask range {below}/{above}"
            )


# ---------------------------------------------------------------- independent check


def check(if_label_url: str, block: int = 7) -> dict:
    """BD1900_2 recomputed from the MTRDR I/F cube (Viviano-Beck et al. 2014 formula) against the SU cube's own
    BD1900_2, per pixel and averaged over `block` x `block` pixels (about one 128 m classifier tile at 18 m)."""
    stem = re.sub(r"\.(xml|lbl)$", "", if_label_url)
    mine = bd1900_2_from_if(if_label_url)
    su_stem = re.sub(r"_if(\d+\w)_mtr3$", r"_su\1_mtr3", stem)
    lab = parse_mtrdr_label(get_text(su_stem + ".lbl"))
    su = clean(
        read_band(http_range(su_stem + ".img"), lab["bands"].index("BD1900_2"), lab["LINES"], lab["LINE_SAMPLES"])
    )
    ok = np.isfinite(mine) & np.isfinite(su)
    h, w = (su.shape[0] // block) * block, (su.shape[1] // block) * block

    def blocks(a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        a = np.where(ok, a, np.nan)[:h, :w].reshape(h // block, block, w // block, block)
        n = np.isfinite(a).sum(axis=(1, 3))
        with np.errstate(invalid="ignore"):
            return np.nanmean(a, axis=(1, 3)), n

    bm, n = blocks(mine)
    bs, _ = blocks(su)
    full = n >= 0.8 * block * block
    slope, offset = np.polyfit(bm[full], bs[full], 1)
    out = {
        "pixels": int(ok.sum()),
        "pixel_corr": float(np.corrcoef(mine[ok], su[ok])[0, 1]),
        "median_su_minus_ours": float(np.median(su[ok] - mine[ok])),
        "blocks": int(full.sum()),
        "block_corr": float(np.corrcoef(bm[full], bs[full])[0, 1]),
        "block_slope": float(slope),
        "block_offset": float(offset),
        "su_p5_p95": [float(v) for v in np.percentile(su[ok], [5, 95])],
    }
    print(json.dumps(out, indent=1))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("coverage", help="MTRDRs over each vetted image (PDS ODE)")
    c.add_argument("sites", type=Path)
    c.add_argument("--out", type=Path, default=Path("data/results/crism_coverage.csv"))
    m = sub.add_parser("measure", help="summary parameters inside and around brain terrain")
    m.add_argument("coverage", type=Path)
    m.add_argument("--masks", type=Path, required=True, help="Mars-Brain-Coral-Network output/ folder")
    m.add_argument("--cache", type=Path, default=Path("data/crism_cache"))
    m.add_argument("--out", type=Path, default=Path("data/results/terrain_crism_inside_outside.csv"))
    k = sub.add_parser("check", help="BD1900_2 recomputed from the I/F cube against the SU cube")
    k.add_argument("label_url", help="an MTRDR I/F label URL (…_if…_mtr3.lbl or .xml)")
    args = ap.parse_args()

    if args.cmd == "coverage":
        from concurrent.futures import ThreadPoolExecutor

        sites = read_sites(args.sites)
        with ThreadPoolExecutor(6) as ex:
            rows = [r for rs in ex.map(coverage_rows, sites) for r in rs]
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with open(args.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"wrote {args.out}: {len(rows)} MTRDRs over {len({r['image_id'] for r in rows})} images")
    elif args.cmd == "measure":
        if not args.masks.is_dir():
            raise SystemExit(f"{args.masks} is not a folder")
        args.cache.mkdir(parents=True, exist_ok=True)
        out = []
        for cov in pick_products(read_coverage(args.coverage)):
            rows = measure(cov, args.masks, args.cache)
            print(
                f"{cov['image_id']} {cov['vetting']} {cov['product']}: {'measured' if rows else 'skipped'}", flush=True
            )
            out += rows
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with open(args.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out[0]))
            w.writeheader()
            w.writerows(out)
        summarize(out)
        print(f"wrote {args.out}")
    else:
        check(args.label_url)


if __name__ == "__main__":
    sys.exit(main())
