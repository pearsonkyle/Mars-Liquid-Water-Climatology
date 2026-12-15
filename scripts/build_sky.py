"""Write the explorer's star sky: bright stars and constellation figures in the frame Mars is drawn in.

The star and constellation files are the ones the Exoplanet Science Lab ships (public/sky/ of
github.com/pearsonkyle/exoplanet-science-lab), built from d3-celestial by Olaf Frohn (BSD 3-Clause), whose stars
come from XHIP (Anderson & Francis 2012, VizieR V/137D): J2000 positions, V magnitudes, B-V colours.
marsclimate.frames turns them into the explorer's frame (orbit north on +y, the Sun at Ls 90 on +x).

Usage: python scripts/build_sky.py [--maglim 6.0] [--source DIR] [--out web/public/data/sky.json]
Without --source the two files are downloaded from raw.githubusercontent.com.
"""
from __future__ import annotations

import argparse
import json
import struct
import sys
import urllib.request
from pathlib import Path

import numpy as np

from marsclimate.frames import MARS_OBLIQUITY_TODAY, equatorial_to_mars_frame

RAW = "https://raw.githubusercontent.com/pearsonkyle/exoplanet-science-lab/main/public/sky/"
SOURCE = ("Stars and constellation figures: d3-celestial by Olaf Frohn (BSD 3-Clause, (c) 2015 Olaf Frohn), "
          "stars from XHIP (Anderson & Francis 2012, VizieR V/137D), as packaged by the Exoplanet Science Lab.")
MAGLIM_RANGE = (1.0, 8.0)


def read_bytes(name: str, source: Path | None) -> bytes:
    if source is not None:
        return (source / name).read_bytes()
    with urllib.request.urlopen(RAW + name, timeout=60) as r:
        return r.read()


def parse_stars(buf: bytes) -> np.ndarray:
    """ESL stars.bin -> N x 4 array of ra, dec (deg), V, B-V (NaN when unknown), brightest first."""
    if buf[:4] != b"ESLS":
        raise ValueError("stars.bin: not an ESL star file")
    (hlen,) = struct.unpack_from("<I", buf, 4)
    head = json.loads(buf[8:8 + hlen])
    rows = []
    for ra, dec, v, bv, _hip in struct.iter_unpack("<ffhhI", buf[8 + hlen:8 + hlen + 16 * head["count"]]):
        rows.append((ra, dec, v / 100, np.nan if bv == 32767 else bv / 1000))
    return np.array(rows)


def radec_vectors(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def to_frame(ra_deg: np.ndarray, dec_deg: np.ndarray) -> list[float]:
    """Flat x, y, z list in the explorer's frame, 4 decimals."""
    return [round(float(c), 4) for c in equatorial_to_mars_frame(radec_vectors(ra_deg, dec_deg)).ravel()]


def build(stars: np.ndarray, con: dict, maglim: float) -> dict:
    keep = stars[stars[:, 2] <= maglim]
    lines = []
    for polylines in con["lines"].values():
        for pl in polylines:
            a = np.asarray(pl, dtype=float).reshape(-1, 2)
            lines.append(to_frame(a[:, 0], a[:, 1]))
    labels = [[name, *to_frame(np.array([ra]), np.array([dec]))]
              for _id, name, ra, dec, rank in con["labels"] if rank <= 2]
    return {
        "source": SOURCE,
        "frame": (f"Mars frame: +y is the orbit's north, +x the Sun's direction from Mars at Ls 90 with today's pole "
                  f"(obliquity {MARS_OBLIQUITY_TODAY:.2f} deg). Built by scripts/build_sky.py."),
        "maglim": maglim,
        "stars": {
            "xyz": to_frame(keep[:, 0], keep[:, 1]),
            "mag": [round(float(m), 2) for m in keep[:, 2]],
            "bv": [None if np.isnan(b) else round(float(b), 2) for b in keep[:, 3]],
        },
        "lines": lines,
        "labels": labels,
    }


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--maglim", type=float, default=6.0, help="faintest V magnitude kept (1 to 8)")
    ap.add_argument("--source", type=Path, default=None, help="folder holding stars.bin and constellations.json")
    ap.add_argument("--out", type=Path, default=Path("web/public/data/sky.json"))
    args = ap.parse_args(argv)
    lo, hi = MAGLIM_RANGE
    if not lo <= args.maglim <= hi:
        sys.exit(f"--maglim must be between {lo} and {hi} (the star file goes to V = 8), got {args.maglim}")
    stars = parse_stars(read_bytes("stars.bin", args.source))
    con = json.loads(read_bytes("constellations.json", args.source))
    sky = build(stars, con, args.maglim)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(sky, separators=(",", ":")))
    print(f"{args.out}: {len(sky['stars']['mag'])} stars to V = {args.maglim}, {len(sky['lines'])} figure lines, "
          f"{len(sky['labels'])} names, {args.out.stat().st_size / 1024:.0f} KB")


if __name__ == "__main__":
    main()
