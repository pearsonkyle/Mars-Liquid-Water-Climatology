"""Plot freeze-thaw over the last 5 and 20 Myr by latitude (from scripts/follow_history.py).

Usage: python scripts/plot_history.py [--csv data/results/freeze_thaw_history.csv] [--out docs/figures/history.png]
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

# two-slot categorical pair (validated default palette, slots 1-2): blue for 20 Myr, orange for 5 Myr
COLORS = {"20myr": "#2a78d6", "5myr": "#e8742c"}
LABELS = {"20myr": "last 20 Myr", "5myr": "last 5 Myr"}


def read(path: Path) -> dict[str, np.ndarray]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise SystemExit(f"{path} is empty")
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", type=Path, default=Path("data/results/freeze_thaw_history.csv"))
    ap.add_argument("--out", type=Path, default=Path("docs/figures/history.png"))
    args = ap.parse_args()
    d = read(args.csv)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (top, bottom) = plt.subplots(2, 1, figsize=(8, 6), sharex=True, constrained_layout=True)
    for key in ("20myr", "5myr"):
        if f"frac_both_{key}" not in d:
            continue
        top.plot(d["lat"], 100 * d[f"frac_both_{key}"], color=COLORS[key], lw=2, label=LABELS[key])
        bottom.plot(d["lat"], d[f"cycles_{key}"] / 1e6, color=COLORS[key], lw=2, label=LABELS[key])
    top.set_ylabel("time with shallow ice\npassing the threshold (%)")
    bottom.set_ylabel("freeze–thaw cycles (millions)")
    bottom.set_xlabel("latitude (°)")
    bottom.set_xticks(range(-90, 91, 30))
    for ax in (top, bottom):
        ax.grid(color="#e6e6e6", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    top.legend(frameon=False)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=150)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
