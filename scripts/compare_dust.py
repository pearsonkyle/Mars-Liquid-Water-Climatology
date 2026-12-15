"""Compare the dust scenarios: where shallow ice and freeze-thaw begin, and how warm the ground gets.

Reads data/results/dust/ice_<name>.npz and buried_0p02m_<name>.npz (scripts/run_freeze_thaw.py
with --dust) and writes docs/DUST.md and docs/figures/dust_profiles.png.

Usage: python scripts/compare_dust.py [--threshold 250] [--obliquity 35]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from marsclimate.dust import DUST_SCENARIOS  # noqa: E402
from marsclimate.scenarios import edges  # noqa: E402

READING = """## Reading it

* **Dust warms the mean and cools the peak.** Sunlight lost by day comes back as glow at night, so the
  annual-mean surface temperature rises (equator, 25° obliquity: 225 K clear, 238 K storm) while the
  hottest afternoons cool a little. A warmer mean pushes the equilibrium ice table deeper, so the ice margin
  moves poleward: at 35° obliquity from about 37° (clear) to 48° (storm).
* **Freeze-thaw follows the ice margin.** Where shallow ice remains, ice at 2 cm crosses 250 K more often
  under dust, and the crossings begin right at the margin (at 40° obliquity: 40°N clear, 28°N dusty,
  38°N storm with northern-summer perihelion). The dusty case at 40° reaches farthest equatorward; this
  is not monotonic in tau because the margin retreats as the crossings spread.
* **Nothing reaches 273 K** in any scenario.

The glow term is a one-layer grey approximation with ``ir_ratio`` = 0.25 chosen, not fitted
(see VALIDATION.md, "Not validated"); treat the dust runs as a sensitivity test, not a prediction.
"""

PERIHELIA = {251.0: "Ls 251 (today, southern summer)", 71.0: "Ls 71 (northern summer)"}


def load(dust_dir: Path, name: str, threshold: float) -> dict[str, np.ndarray]:
    with np.load(dust_dir / f"ice_{name}.npz") as g, np.load(dust_dir / f"buried_0p02m_{name}.npz") as b:
        q = [float(t) for t in b["thresholds"]].index(threshold)
        return {"lat": g["lat"], "obliquity": g["obliquity"], "ls_perihelion": g["ls_perihelion"],
                "z": g["z_ice"], "cycles": b["cycles"][:, :, q], "tmax_ice": b["tmax_ice"],
                "surface_mean": g["surface_mean"], "surface_max": g["surface_max"], "tau": float(g["dust_tau"])}


def fmt(v: float) -> str:
    return "none" if np.isnan(v) else f"{abs(v):.0f}°{'N' if v > 0 else 'S'}"


def table(runs: dict[str, dict[str, np.ndarray]]) -> str:
    lines = ["| Dust | τ | Perihelion | Obliquity | Ice within 1 m from | Freeze–thaw from "
             "| Equator mean T | Max T at 40°N |",
             "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for name, r in runs.items():
        lat = r["lat"]
        eq, n40 = int(np.argmin(abs(lat))), int(np.argmin(abs(lat - 40)))
        for p, lp in enumerate(r["ls_perihelion"]):
            for o, obl in enumerate(r["obliquity"]):
                e = edges(lat, r["z"][p, o], r["cycles"][p, o])
                lines.append(
                    f"| {name} | {r['tau']:.1f} | Ls {lp:.0f} | {obl:.0f}° | {fmt(e['ice_north'])} / "
                    f"{fmt(e['ice_south'])} | {fmt(e['thaw_north'])} / {fmt(e['thaw_south'])} | "
                    f"{r['surface_mean'][p, o, eq]:.0f} K | {r['surface_max'][p, o, n40]:.0f} K |")
    return "\n".join(lines)


def figure(runs: dict[str, dict[str, np.ndarray]], obliquity: float, out: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # one sequential blue ramp, light (clear) to dark (storm): dust load is a magnitude
    colors = ["#9ecae1", "#4292c6", "#2171b5", "#08306b"]
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.4), sharex=True, constrained_layout=True)
    for col, lp in enumerate((251.0, 71.0)):
        for (name, r), c in zip(runs.items(), colors, strict=False):
            p = int(np.argmin(abs(r["ls_perihelion"] - lp)))
            o = int(np.argmin(abs(r["obliquity"] - obliquity)))
            lat = r["lat"]
            label = f"{name} (τ {r['tau']:.1f})"
            axes[0, col].plot(lat, r["z"][p, o], color=c, lw=2, label=label)
            axes[1, col].plot(lat, np.where(r["z"][p, o] <= 1.0, r["cycles"][p, o], np.nan), color=c, lw=2)
        axes[0, col].set_title(f"{PERIHELIA[lp]}, obliquity {obliquity:.0f}°", fontsize=10)
        axes[0, col].set_ylim(1.0, 0)
        axes[1, col].set_xlabel("latitude (°)")
        for ax in axes[:, col]:
            ax.grid(color="#e6e6e6", lw=0.6)
            ax.spines[["top", "right"]].set_visible(False)
    axes[0, 0].set_ylabel("equilibrium ice table (m)")
    axes[1, 0].set_ylabel("crossings a year, ice at 2 cm\n(only where the ice table is within 1 m)")
    axes[0, 0].legend(frameon=False, fontsize=9)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dust-dir", type=Path, default=Path("data/results/dust"))
    ap.add_argument("--threshold", type=float, default=250.0)
    ap.add_argument("--obliquity", type=float, default=35.0, help="obliquity shown in the figure")
    args = ap.parse_args()
    names = [n for n in DUST_SCENARIOS if (args.dust_dir / f"ice_{n}.npz").exists()
             and (args.dust_dir / f"buried_0p02m_{n}.npz").exists()]
    if not names:
        raise SystemExit(f"no dust runs in {args.dust_dir}; see docs/REPRODUCE.md")
    runs = {n: load(args.dust_dir, n, args.threshold) for n in names}
    body = table(runs)
    md = Path("docs/DUST.md")
    md.write_text(
        "# Dust scenarios\n\nGenerated by `scripts/compare_dust.py` from `data/results/dust/` "
        f"(2° latitude, thermal inertia 250, albedo 0.25, {args.threshold:.0f} K threshold). "
        "Edges are the most equatorward latitude in each hemisphere (north / south).\n\n"
        + body + "\n\n![Ice table and freeze-thaw by dust load](figures/dust_profiles.png)\n\n" + READING)
    figure(runs, args.obliquity, Path("docs/figures/dust_profiles.png"))
    print(body)


if __name__ == "__main__":
    main()
