"""Write web/public/data/ages.json: dated surfaces for the explorer's timeline.

The first source is Morgan, Noe Dobrea, Pearson & Altinok (2025, PSJ 6:200), Table 1: crater retention ages of
concentric crater fill (CCF), lobate debris aprons (LDA), lineated valley fill (LVF) and plains carrying brain
terrain, from fresh, fresh-plus-partly-degraded and all craters (Hartmann & Daubar 2016 production function,
Michael 2013 chronology). The table is copied from Mars-Crater-Classifier (`data/reference/`), which reproduces
it to within 4%. Ages from that repository's classifier can be added later as rows with another `source`; the
timeline draws every source and names it.

Usage: python scripts/export_ages.py [--table data/reference/morgan2025_table1.csv] [--extra more_ages.csv]
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

MORGAN = "Morgan et al. 2025, PSJ 6:200, Table 1"
COLUMNS = ["region", "landform", "area_km2", "population", "fit", "age_ma", "err_ma", "d_min_m", "d_max_m", "n"]


def read_table(path: Path, source: str = MORGAN) -> list[dict]:
    """Rows of a crater-age table (comment lines start with #); stops with a message on a bad row."""
    with open(path, newline="") as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    reader = csv.reader(lines)
    header = next(reader)
    if header[: len(COLUMNS)] != COLUMNS:
        raise SystemExit(f"{path}: columns must be {COLUMNS}")
    out = []
    for k, row in enumerate(reader, start=2):
        if len(row) < len(COLUMNS):
            raise SystemExit(f"{path}: row {k} has {len(row)} columns, needs {len(COLUMNS)}")
        r = dict(zip(COLUMNS, row, strict=False))
        try:
            age, err = float(r["age_ma"]), float(r["err_ma"])
            n, fit = int(r["n"]), int(r["fit"])
        except ValueError as e:
            raise SystemExit(f"{path}: row {k}: {e}") from e
        if not (0 < age < 4500 and 0 <= err < age * 2 and n > 0):
            raise SystemExit(f"{path}: row {k}: age must be 0-4500 Ma with a smaller error and n > 0")
        source_here = row[len(COLUMNS)] if len(row) > len(COLUMNS) and row[len(COLUMNS)] else source
        out.append({"region": r["region"], "landform": r["landform"], "population": r["population"], "fit": fit,
                    "age_ma": age, "err_ma": err, "n": n, "d_min_m": float(r["d_min_m"]),
                    "d_max_m": float(r["d_max_m"]), "source": source_here})
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    root = Path(__file__).resolve().parents[1]
    ap.add_argument("--table", type=Path, default=root / "data/reference/morgan2025_table1.csv")
    ap.add_argument("--extra", type=Path, nargs="*", default=[],
                    help="more tables in the same columns plus a final 'source' column (e.g. classifier ages)")
    ap.add_argument("--out", type=Path, default=root / "web/public/data/ages.json")
    args = ap.parse_args()
    rows = read_table(args.table)
    for extra in args.extra:
        rows += read_table(extra, source=f"{extra.name}")
    args.out.write_text(json.dumps({"ages": rows}, indent=1))
    print(f"wrote {args.out}: {len(rows)} ages from {len({r['source'] for r in rows})} source(s)")


if __name__ == "__main__":
    main()
