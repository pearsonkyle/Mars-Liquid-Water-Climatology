"""Per-site THEMIS overlays for the story's site popup.

For each vetted site with a cached THEMIS inertia grid (scripts/terrain_thermal.py), writes
  <out>/<name>_ti.png        the inertia around the image relative to its surroundings (blue lower, red higher,
                             transparent where THEMIS has no value), one pixel per 100 m grid cell, north up,
                             equirectangular between the bounds in index.json
  <out>/<name>_figure.png    a titled figure: that map with brain-terrain tiles, the HiRISE footprint and the
                             2-6 km ring outlined, and every night image's brain-minus-rest contrast through the
                             year with the moved-mask range (data/results/themis_seasons.csv)
  <out>/index.json           bounds, colour scale and the site's numbers per site

Usage:
  python scripts/site_overlays.py --masks ../Mars-Brain-Coral-Network/output --out data/results/overlays
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from terrain_thermal import (  # noqa: E402
    FAR_RING_M,
    MARGIN_DEG,
    PDS,
    TILE_PX,
    cached,
    latlon_pixel,
    mask_shape,
    outside_distance_m,
    parse_label,
    rdr_dir,
)

SPAN = 0.25  # colour scale: +-25% of the surroundings' inertia


def grid_masks(lab: dict[str, float], brain: np.ndarray, shape: tuple[int, int], north: float, west: float,
               ppd: float) -> dict[str, np.ndarray]:
    """Boolean grids (rows south, columns east) of brain-terrain tiles, the HiRISE footprint and the far ring."""
    r, c = np.mgrid[0:shape[0], 0:shape[1]]
    line, sample = latlon_pixel(lab, north - (r + 0.5) / ppd, west + (c + 0.5) / ppd)
    inside = (line >= 0) & (line < lab["LINES"]) & (sample >= 0) & (sample < lab["LINE_SAMPLES"])
    ti, tj = np.floor(line / TILE_PX).astype(int), np.floor(sample / TILE_PX).astype(int)
    ok = inside & (ti >= 0) & (ti < brain.shape[0]) & (tj >= 0) & (tj < brain.shape[1])
    b = np.zeros(shape, bool)
    b[ok] = brain[ti[ok], tj[ok]]
    d = outside_distance_m(lab, line, sample)
    ring = (d >= FAR_RING_M[0]) & (d <= FAR_RING_M[1])
    return {"brain": b, "footprint": inside, "ring": ring}


def relative_rgb(grid: np.ndarray, reference: float, span: float = SPAN) -> np.ndarray:
    """RGBA uint8: (grid / reference - 1) on a blue-white-red scale of +-span; alpha 0 where grid is not finite."""
    x = np.clip((grid / reference - 1) / span, -1, 1)
    good = np.isfinite(x)
    x = np.where(good, x, 0.0)
    lo, hi = np.clip(-x, 0, 1), np.clip(x, 0, 1)
    red = 1 - lo * 0.75
    blue = 1 - hi * 0.75
    green = 1 - np.maximum(lo, hi) * 0.7
    rgba = np.stack([red, green, blue, good.astype(float)], axis=-1)
    return (rgba * 255).round().astype(np.uint8)


def figure(path: Path, name: str, vetting: str, grid: np.ndarray, masks: dict[str, np.ndarray], ref: float,
           extent: list[float], nights: list[dict[str, str]]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.4), gridspec_kw={"width_ratios": [1, 1.25]})
    im = a.imshow(100 * (grid / ref - 1), cmap="RdBu_r", vmin=-100 * SPAN, vmax=100 * SPAN, extent=extent,
                  origin="upper", interpolation="nearest")
    for key, style in (("footprint", {"colors": "k", "linewidths": 1.0}),
                       ("brain", {"colors": "#1b7837", "linewidths": 1.2}),
                       ("ring", {"colors": "0.4", "linewidths": 0.6, "linestyles": "dashed"})):
        if masks[key].any():
            a.contour(masks[key].astype(float), levels=[0.5], extent=extent, origin="upper", **style)
    a.set_xlabel("Longitude (°E)")
    a.set_ylabel("Latitude (°N)")
    a.set_aspect(1 / np.cos(np.radians(np.mean(extent[2:]))))
    fig.colorbar(im, ax=a, label="THEMIS inertia vs rest of image (%)", shrink=0.85)
    a.set_title("Inertia: green = brain terrain, black = HiRISE, dashed = 2-6 km", fontsize=8)
    if nights:
        ls = np.array([float(r["ls"]) for r in nights])
        d = np.array([float(r["difference"]) for r in nights])
        lo = np.array([float(r["random_lo"]) if r.get("random_lo") else np.nan for r in nights])
        hi = np.array([float(r["random_hi"]) if r.get("random_hi") else np.nan for r in nights])
        b.vlines(ls, lo, hi, color="0.75", lw=3, label="moved mask, 2.5-97.5%")
        b.scatter(ls, d, c="#2166ac", s=18, zorder=3, label="brain terrain − rest")
        b.axhline(0, color="0.3", lw=0.6)
        b.legend(fontsize=8, loc="best")
    else:
        b.text(0.5, 0.5, "no night image with 20 THEMIS pixels on brain terrain", ha="center",
               transform=b.transAxes, fontsize=9)
    b.set_xlim(0, 360)
    b.set_xlabel("Solar longitude, Ls (°)")
    b.set_ylabel("Night brightness temperature difference (K)")
    b.set_title("THEMIS night images (band 9)", fontsize=8)
    fig.suptitle(f"{name} ({ {'yes': 'confirmed', 'maybe': 'maybe', 'no': 'rejected'}.get(vetting, vetting) })")
    fig.tight_layout()
    fig.savefig(path, dpi=130, facecolor="white")
    plt.close(fig)


def main() -> None:
    from PIL import Image

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--terrain", type=Path, default=Path("data/results/terrain_ti_inside_outside.csv"))
    ap.add_argument("--seasons", type=Path, default=Path("data/results/themis_seasons.csv"))
    ap.add_argument("--masks", type=Path, required=True, help="Mars-Brain-Coral-Network output/ folder")
    ap.add_argument("--cache", type=Path, default=Path("data/thermal_maps/hirise"))
    ap.add_argument("--min-px", type=int, default=20)
    ap.add_argument("--no-figures", action="store_true", help="write only the overlay PNGs and the index")
    ap.add_argument("--out", type=Path, default=Path("data/results/overlays"))
    args = ap.parse_args()
    if args.min_px < 1:
        raise SystemExit("--min-px must be at least 1")
    with open(args.terrain, newline="") as fh:
        sites = [r for r in csv.DictReader(fh) if r["vetting"] in ("yes", "maybe", "no")]
    with open(args.seasons, newline="") as fh:
        seasons = [r for r in csv.DictReader(fh) if int(r["px_brain"]) >= args.min_px]
    args.out.mkdir(parents=True, exist_ok=True)
    index = {"colour_scale": {"quantity": "THEMIS thermal inertia / median of the image's other tiles - 1",
                              "min": -SPAN, "max": SPAN, "colours": "blue lower, white equal, red higher"},
             "sites": {}}
    for row in sites:
        name = row["name"]
        gfile = args.cache / f"{name}_themis_ti_m{MARGIN_DEG:g}.npy"
        mfile = args.masks / f"{name}_RED" / f"{name}_RED_classifier_mask.png"
        lfile = args.cache / f"{name}_RED.LBL"
        if not (gfile.exists() and mfile.exists()):
            continue
        lab = parse_label(cached(f"{PDS}/RDR/{rdr_dir(name)}/{name}_RED.LBL", lfile).decode("latin1"))
        brain = np.array(Image.open(mfile)) > 0
        if brain.shape != mask_shape(lab):
            continue
        grid = np.load(gfile).astype(float)
        grid[grid <= 0] = np.nan
        north = lab["MAXIMUM_LATITUDE"] + MARGIN_DEG
        south = lab["MINIMUM_LATITUDE"] - MARGIN_DEG
        west = lab["WESTERNMOST_LONGITUDE"] - MARGIN_DEG
        east = lab["EASTERNMOST_LONGITUDE"] + MARGIN_DEG
        if east < west:
            east += 360.0
        ppd = grid.shape[1] / (east - west)
        masks = grid_masks(lab, brain, grid.shape, north, west, ppd)
        ref = float(row["ti_other"])
        Image.fromarray(relative_rgb(grid, ref)).save(args.out / f"{name}_ti.png")
        nights = [r for r in seasons if r["name"] == name]
        if not args.no_figures:
            figure(args.out / f"{name}_figure.png", name, row["vetting"], grid, masks, ref,
                   [west, east, south, north], nights)
        night_d = [float(r["difference"]) for r in nights]
        index["sites"][name] = {
            "vetting": row["vetting"], "bounds": {"south": south, "north": north, "west": west, "east": east},
            "overlay": f"{name}_ti.png", "figure": None if args.no_figures else f"{name}_figure.png",
            "ti_brain": float(row["ti_brain"]), "ti_other": ref,
            "ti_far_2_6km": float(row["ti_far_2_6km"]) if row.get("ti_far_2_6km") else None,
            "night_images": len(nights),
            "night_difference_median_K": float(np.median(night_d)) if night_d else None}
    (args.out / "index.json").write_text(json.dumps(index, indent=1))
    print(f"wrote {len(index['sites'])} sites to {args.out}")


if __name__ == "__main__":
    sys.exit(main())
