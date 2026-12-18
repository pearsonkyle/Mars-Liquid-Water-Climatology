"""Separate thermal inertia, 12.6 um emissivity and albedo in brain terrain's temperature contrast.

At night a less inert surface and a less emissive one both read colder in THEMIS band 9, by nearly the
same amount through the year, so night images alone cannot tell them apart. By day they part: lower
inertia makes the afternoon warmer, lower emissivity still reads colder, and a brighter surface (higher
albedo) is colder by day and hardly different at night.

This script takes the brain-terrain minus rest-of-image brightness temperature from THEMIS night images
(data/results/themis_seasons.csv) and day images (themis_days.csv, scripts/themis_seasons.py --day), groups
them by time of day and Ls quarter, and fits the group medians with three templates at once:
  inertia     the thermal model with the surroundings' inertia lowered by 4.5% (the inertia map's contrast)
  emissivity  1% lower emissivity at 12.57 um, applied to the model temperature through the Planck function
              (B(T_b) = eps B(T)); the kinetic temperature is left as it is
  albedo      the thermal model with albedo 0.01 higher
Each amplitude is in those units (1 means exactly that change; negative flips it).

Usage:
  python scripts/surface_contrast_fit.py --out data/results/surface_contrast_fit.json
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

from marsclimate.orbit import SOL_SECONDS, Orbit
from marsclimate.thermal import Column, run_model

sys.path.insert(0, str(Path(__file__).resolve().parent))
from season_signature import value_at  # noqa: E402

C2_UM_K = 14387.77
BAND9_UM = 12.57
INERTIA_STEP = 0.045
ALBEDO_STEP = 0.01
EMISSIVITY_STEP = -0.01


def brightness_from_emissivity(t: float | np.ndarray, eps: float, lam_um: float = BAND9_UM) -> np.ndarray:
    """Brightness temperature of a surface at kinetic temperature t with emissivity eps (Planck inversion)."""
    x = C2_UM_K / (lam_um * np.asarray(t, float))
    return C2_UM_K / lam_um / np.log1p(np.expm1(x) / eps)


def emissivity_template(t: float | np.ndarray, d_eps: float = EMISSIVITY_STEP) -> np.ndarray:
    """Brightness temperature change for an emissivity change d_eps from 1 (linearised: ln(1+d) T / x)."""
    x = C2_UM_K / (BAND9_UM * np.asarray(t, float))
    return np.log1p(d_eps) * np.asarray(t, float) / (x / -np.expm1(-x))


def joint_fit(meas: np.ndarray, err: np.ndarray, templates: dict[str, np.ndarray]) -> dict:
    """Weighted least squares meas = sum_k a_k template_k; amplitudes, their errors and chi^2."""
    names = list(templates)
    x = np.column_stack([templates[k] for k in names]) / err[:, None]
    y = meas / err
    coef, *_ = np.linalg.lstsq(x, y, rcond=None)
    cov = np.linalg.pinv(x.T @ x)
    chi2 = float(((y - x @ coef) ** 2).sum())
    return {"amplitude": dict(zip(names, map(float, coef), strict=True)),
            "error": dict(zip(names, map(float, np.sqrt(np.diag(cov))), strict=True)),
            "chi2": chi2, "dof": int(meas.size - len(names))}


def group_of(local_time: float, ls: float) -> tuple[str, int]:
    """Part of the sol (predawn 0-6 h, morning 6-12, afternoon 12-18, evening 18-24) and Ls quarter."""
    parts = ("predawn", "morning", "afternoon", "evening")
    return parts[int(local_time % 24 // 6)], int(ls % 360 // 90) * 90


def profile_bound(meas: np.ndarray, err: np.ndarray, templates: dict[str, np.ndarray], name: str,
                  grid: np.ndarray, delta_chi2: float = 4.0) -> tuple[float, float]:
    """Range of one amplitude with the others refitted at each grid value: chi^2 within delta_chi2 of its least."""
    others = {k: v for k, v in templates.items() if k != name}
    chi = []
    for a in grid:
        rest = meas - a * templates[name]
        if others:
            chi.append(joint_fit(rest, err, others)["chi2"])
        else:
            chi.append(float((((rest) / err) ** 2).sum()))
    chi = np.array(chi)
    ok = grid[chi <= chi.min() + delta_chi2]
    return float(ok.min()), float(ok.max())


def subset_fits(meas: np.ndarray, err: np.ndarray, templates: dict[str, np.ndarray]) -> list[dict]:
    """Every one- and two-template fit plus all three, so a degenerate joint fit can be read against simpler ones."""
    names = list(templates)
    sets = [[k] for k in names] + [[a, b] for i, a in enumerate(names) for b in names[i + 1:]] + [names]
    out = []
    for keys in sets:
        if meas.size <= len(keys):
            continue
        out.append({"templates": keys, **joint_fit(meas, err, {k: templates[k] for k in keys})})
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nights", type=Path, default=Path("data/results/themis_seasons.csv"))
    ap.add_argument("--days", type=Path, default=Path("data/results/themis_days.csv"))
    ap.add_argument("--terrain", type=Path, default=Path("data/results/terrain_ti_inside_outside.csv"))
    ap.add_argument("--sites", type=Path, default=Path("data/sites/brain_terrain_sites.csv"))
    ap.add_argument("--min-px", type=int, default=20)
    ap.add_argument("--out", type=Path, default=Path("data/results/surface_contrast_fit.json"))
    args = ap.parse_args()
    for f in (args.nights, args.days):
        if not f.exists():
            raise SystemExit(f"{f} is missing: run scripts/themis_seasons.py (and with --day)")
    rows = []
    for f in (args.nights, args.days):
        with open(f, newline="") as fh:
            rows += [r for r in csv.DictReader(fh) if int(r["px_brain"]) >= args.min_px and float(r["lat"]) > 0]
    with open(args.terrain, newline="") as fh:
        base_ti = float(np.median([float(r["ti_other"]) for r in csv.DictReader(fh) if r["vetting"] == "yes"]))
    with open(args.sites, newline="") as fh:
        base_alb = float(np.median([float(r["albedo"]) for r in csv.DictReader(fh) if r["vetting"] == "yes"]))
    lats = np.arange(np.floor(min(float(r["lat"]) for r in rows)), max(float(r["lat"]) for r in rows) + 2.5, 2.5)
    cases = [(base_ti, base_alb), (base_ti * (1 - INERTIA_STEP), base_alb), (base_ti, base_alb + ALBEDO_STEP)]
    orbit = Orbit(obliquity=25.19, ls_perihelion=251.0)
    col = Column(latitude_deg=np.repeat(lats, 3), thermal_inertia=np.tile([c[0] for c in cases], lats.size),
                 albedo=np.tile([c[1] for c in cases], lats.size))
    res = run_model(orbit, col, years=3, steps_per_sol=48, record_surface=True)
    sps = 48
    ls_sol = orbit.ls_at(np.arange(res.surface_series.shape[0] // sps) * SOL_SECONDS)

    def at(r: dict) -> np.ndarray:
        v = value_at(res.surface_series, ls_sol, sps, float(r["ls"]), float(r["local_time"])).reshape(lats.size, 3)
        return np.array([np.interp(float(r["lat"]), lats, v[:, k]) for k in range(3)])

    out: dict = {"base_ti": base_ti, "base_albedo": base_alb, "units": {
        "inertia": f"{INERTIA_STEP * 100:g}% lower thermal inertia", "emissivity": "1% lower emissivity at 12.57 um",
        "albedo": f"albedo {ALBEDO_STEP:g} higher"}, "fits": {}}
    for v in ("yes", "no"):
        sel = [r for r in rows if r["vetting"] == v]
        groups: dict = {}
        for r in sel:
            groups.setdefault(group_of(float(r["local_time"]), float(r["ls"])), []).append(r)
        rng = np.random.default_rng(0)
        meas, err, temp, table = [], [], {"inertia": [], "emissivity": [], "albedo": []}, []
        for key in sorted(groups):
            g = groups[key]
            if len(g) < 10:
                continue
            m = np.array([float(r["difference"]) for r in g])
            boot = np.median(m[rng.integers(0, m.size, (2000, m.size))], axis=1)
            e = max(float(np.diff(np.percentile(boot, [16, 84]))[0] / 2), 0.02)
            t3 = np.array([at(r) for r in g])
            tmpl = {"inertia": float(np.median(t3[:, 1] - t3[:, 0])),
                    "emissivity": float(np.median(emissivity_template(t3[:, 0]))),
                    "albedo": float(np.median(t3[:, 2] - t3[:, 0]))}
            meas.append(float(np.median(m)))
            err.append(e)
            for k in temp:
                temp[k].append(tmpl[k])
            table.append({"time": key[0], "ls": [key[1], key[1] + 90], "n": len(g), "median": meas[-1], "error": e,
                          "templates": tmpl})
        if len(meas) < 4:
            continue
        mv, ev = np.array(meas), np.array(err)
        tv = {k: np.array(x) for k, x in temp.items()}
        fit = joint_fit(mv, ev, tv)
        grid = np.linspace(-10, 10, 4001)
        bound = {k: profile_bound(mv, ev, {"inertia": tv["inertia"], k: tv[k]}, k, grid)
                 for k in ("emissivity", "albedo")}
        out["fits"][v] = {"groups": table, **fit, "subsets": subset_fits(mv, ev, tv),
                          "bound_with_inertia_2sigma": bound}
        print(f"{v}: {len(sel)} images in {len(meas)} groups")
        for g in table:
            t = " ".join(f"{k} {x:+.2f}" for k, x in g["templates"].items())
            print(f"    {g['time']:9s} Ls {g['ls'][0]:3d}: {g['median']:+.2f} ± {g['error']:.2f} (n={g['n']}) | {t}")
        a, e = fit["amplitude"], fit["error"]
        print("    amplitudes: " + ", ".join(f"{k} {a[k]:+.2f} ± {e[k]:.2f}" for k in a)
              + f"; chi2 {fit['chi2']:.1f} for {fit['dof']} dof")
        for sub in out["fits"][v]["subsets"]:
            a = ", ".join(f"{k} {sub['amplitude'][k]:+.2f} ± {sub['error'][k]:.2f}" for k in sub["templates"])
            print(f"      {'+'.join(sub['templates']):28s} {a}; chi2 {sub['chi2']:.1f}/{sub['dof']}")
        for k, (lo, hi) in bound.items():
            print(f"    {k} with inertia free, 2 sigma: {lo:+.2f} to {hi:+.2f} (units above)")
    args.out.write_text(json.dumps(out, indent=1))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    sys.exit(main())
