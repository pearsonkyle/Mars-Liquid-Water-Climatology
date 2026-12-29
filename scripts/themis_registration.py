"""Is the night contrast tied to the brain-terrain tiles, or to how THEMIS and HiRISE are registered?

Recomputes the brain-terrain minus rest-of-image night temperature (scripts/themis_seasons.py) with the
THEMIS pixels moved by 1 to 4 pixels (100 to 400 m) in eight directions, and by 8 to 32 pixels (0.8 to
3.2 km) east and west. A contrast that belongs to the
brain terrain is strongest at zero shift and fades as the shift grows past a tile (128-256 m). If THEMIS
were misregistered by a pixel or more, some shift would give a stronger contrast than zero.

Uses the cached THEMIS rows and HiRISE labels; run scripts/themis_seasons.py first.

Usage:
  python scripts/themis_registration.py --out data/results/themis_registration.json
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from terrain_thermal import PDS, cached, mask_shape, parse_label, rdr_dir, valid_tiles  # noqa: E402
from themis_seasons import measure_image  # noqa: E402

# all directions to 4 pixels; beyond, east-west only (the cached THEMIS rows span the HiRISE image's
# latitudes plus 0.01 degree, while each row holds the whole THEMIS swath, about 32 km)
SHIFTS = [(0, 0)] + [(k * dl, k * ds) for k in (1, 2, 4) for dl, ds in
                     ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1))] + [
    (0, k * ds) for k in (8, 16, 32) for ds in (1, -1)]


def profile(by_shift: dict[tuple[int, int], list[float]]) -> list[dict]:
    """Median contrast per shift distance (pixels), over images and directions."""
    out = []
    for k in sorted({max(abs(a), abs(b)) for a, b in by_shift}):
        v = np.concatenate([by_shift[s] for s in by_shift if max(abs(s[0]), abs(s[1])) == k])
        out.append({"shift_px": int(k), "n": int(v.size), "median": float(np.median(v))})
    return out


def main() -> None:
    from PIL import Image

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seasons", type=Path, default=Path("data/results/themis_seasons.csv"))
    ap.add_argument("--masks", type=Path, default=Path("../Mars-Brain-Coral-Network/output"))
    ap.add_argument("--cache", type=Path, default=Path("data/thermal_maps/themis"))
    ap.add_argument("--hirise-cache", type=Path, default=Path("data/thermal_maps/hirise"))
    ap.add_argument("--vetting", default="yes")
    ap.add_argument("--out", type=Path, default=Path("data/results/themis_registration.json"))
    args = ap.parse_args()
    with open(args.seasons, newline="") as fh:
        rows = [r for r in csv.DictReader(fh) if r["vetting"] == args.vetting and int(r["px_brain"]) >= 20]
    if not rows:
        raise SystemExit(f"no rows with vetting {args.vetting!r} in {args.seasons}")
    by_shift: dict[tuple[int, int], list[float]] = {s: [] for s in SHIFTS}
    best = []
    sites: dict[str, tuple] = {}
    for r in rows:
        name = r["name"]
        if name not in sites:
            hlab = parse_label(cached(f"{PDS}/RDR/{rdr_dir(name)}/{name}_RED.LBL",
                                      args.hirise_cache / f"{name}_RED.LBL").decode("latin1"))
            brain = np.array(Image.open(args.masks / f"{name}_RED" / f"{name}_RED_classifier_mask.png")) > 0
            jpg = cached("", args.hirise_cache / f"{name}_RED.thumb.jpg")
            valid = valid_tiles(np.array(Image.open(io.BytesIO(jpg)).convert("L"), float), mask_shape(hlab))
            sites[name] = (hlab, brain, valid)
        hlab, brain, valid = sites[name]
        img = {"id": r["themis"], "url": ""}
        vals = {}
        for s in SHIFTS:
            c = measure_image(img, hlab, brain, valid, args.cache, shift=s, controls=False)
            if c:
                vals[s] = c["t_brain"] - c["t_other"]
        if len(vals) == len(SHIFTS):
            for s, v in vals.items():
                by_shift[s].append(v)
            best.append(min(vals, key=vals.get))
    prof = profile(by_shift)
    at_zero = sum(b == (0, 0) for b in best)
    near = [s for s in SHIFTS if max(abs(s[0]), abs(s[1])) <= 2]
    direction = {f"{s[0]},{s[1]}": float(np.median(by_shift[s])) for s in near}
    out = {"vetting": args.vetting, "images": len(best), "profile": prof,
           "coldest_at_zero_shift": at_zero, "shifts_tried": len(SHIFTS), "by_direction_le_2px": direction}
    for p in prof:
        print(f"shift {p['shift_px']} px: median contrast {p['median']:+.3f} K ({p['n']} image-directions)")
    print(f"coldest at zero shift in {at_zero} of {len(best)} images ({len(SHIFTS)} shifts each)")
    args.out.write_text(json.dumps(out, indent=1))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    sys.exit(main())
