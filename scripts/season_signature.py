"""Which buried structure explains brain terrain's night temperatures through the year?

Reads data/results/themis_seasons.csv (scripts/themis_seasons.py): for every site and THEMIS night
image, the mean brightness temperature on brain terrain minus the rest of the HiRISE image. Runs the
thermal model for the surroundings (uniform ground, the measured median inertia) and for two ways brain
terrain could differ:
  fine    a surface `fine_fraction` less thermally inert (finer or less indurated material), no ice
  ice_z   the same surface over ice-cemented ground (TI 2000) z metres down
and takes each template's temperature difference at the image's latitude, Ls and local time. Each
template is fitted to the measurements as measured = scale * template + offset (the offset takes any
constant difference such as emissivity or albedo). A template that explains the seasonal pattern fits
with a positive scale and a high r^2; a 5-10 cm ice table predicts colder pre-dawn brain terrain in
some seasons and warmer in others, while a finer surface is colder all year.

Usage:
  python scripts/season_signature.py --out data/results/season_signature.json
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

ICE_DEPTHS = np.array([0.02, 0.05, 0.075, 0.1, 0.15, 0.3])


def value_at(series: np.ndarray, ls_sol: np.ndarray, steps_per_sol: int, ls: float, local_time: float) -> np.ndarray:
    """Model values (one per column) on the sol whose Ls is nearest, linearly between time steps."""
    d = np.abs((ls_sol - ls + 180.0) % 360.0 - 180.0)
    sol = int(np.argmin(d))
    x = local_time / 24.0 * steps_per_sol
    j0 = int(np.floor(x)) % steps_per_sol
    j1 = (j0 + 1) % steps_per_sol
    f = x - np.floor(x)
    a = series[sol * steps_per_sol + j0]
    b = series[min(sol * steps_per_sol + j1 + (steps_per_sol if j1 < j0 else 0), series.shape[0] - 1)]
    return (1 - f) * a + f * b


def fit_template(measured: np.ndarray, template: np.ndarray) -> dict:
    """Least squares measured = scale * template + offset, with r^2 and the scale's standard error."""
    x = np.column_stack([template, np.ones_like(template)])
    coef, *_ = np.linalg.lstsq(x, measured, rcond=None)
    resid = measured - x @ coef
    dof = max(measured.size - 2, 1)
    cov = np.linalg.inv(x.T @ x) * (resid @ resid) / dof
    tot = ((measured - measured.mean()) ** 2).sum()
    return {"scale": float(coef[0]), "scale_err": float(np.sqrt(cov[0, 0])), "offset": float(coef[1]),
            "r2": float(1 - (resid @ resid) / tot) if tot > 0 else 0.0, "rms": float(np.sqrt((resid**2).mean())),
            "n": int(measured.size)}


def group_key(ls: float, local_time: float) -> tuple[str, int]:
    """Before dawn or after dusk, and the Ls quarter."""
    return ("dawn" if local_time < 12 else "dusk", int(ls // 90) * 90)


def group_chi2(meas: np.ndarray, err: np.ndarray, template: np.ndarray) -> dict:
    """chi^2 of group medians against a template scaled by one factor s >= 0 (the contrast's size is not known,
    its seasonal shape is what is tested); dof = groups - 1."""
    w = 1.0 / err**2
    s = max(float((w * meas * template).sum() / max((w * template**2).sum(), 1e-12)), 0.0)
    chi2 = float((w * (meas - s * template) ** 2).sum())
    return {"scale": s, "chi2": chi2, "dof": int(meas.size - 1)}


def model_templates(lats: np.ndarray, base_ti: float, fine_fraction: float, ice_depths: np.ndarray,
                    albedo: float = 0.245, years: int = 3, steps_per_sol: int = 48) -> dict:
    """Run every case at every latitude; return a function giving each template's difference."""
    if not 0 < fine_fraction < 1 or base_ti <= 0:
        raise ValueError("fine_fraction must be 0-1 and base_ti positive")
    names = ["base", "fine"] + [f"ice_{z:g}" for z in ice_depths]
    nc = len(names)
    lat_col = np.repeat(lats, nc)
    ti = np.tile([base_ti, base_ti * (1 - fine_fraction)] + [base_ti] * len(ice_depths), lats.size)
    ice = np.tile([np.nan, np.nan] + list(ice_depths), lats.size)
    orbit = Orbit(obliquity=25.19, ls_perihelion=251.0)
    res = run_model(orbit, Column(latitude_deg=lat_col, albedo=albedo, thermal_inertia=ti, ice_depth=ice),
                    years=years, steps_per_sol=steps_per_sol, record_surface=True)
    n_sols = res.surface_series.shape[0] // steps_per_sol
    ls_sol = orbit.ls_at(np.arange(n_sols) * SOL_SECONDS)
    series = res.surface_series

    def value(lat: float, ls: float, local_time: float) -> dict[str, float]:
        v = value_at(series, ls_sol, steps_per_sol, ls, local_time).reshape(lats.size, nc)
        if lats.size == 1:
            row = v[0]
        else:
            row = np.array([np.interp(lat, lats, v[:, k]) for k in range(nc)])
        return {n: float(row[k] - row[0]) for k, n in enumerate(names) if n != "base"}

    return {"value": value, "names": names[1:]}


VETTED_GROUPS = ("yes", "maybe", "no")
CANDIDATE_GROUPS = ("candidate strong", "candidate weak", "candidate faint")


LOCATION_DEG = 0.1  # about 6 km: repeat images of one place fall in one cell


def place_index(lat: np.ndarray, lon: np.ndarray, cell: float = LOCATION_DEG) -> list[list[int]]:
    """Indices of the rows grouped by place (``cell``-degree cells), so a slope imaged many times counts once."""
    lat, lon = np.asarray(lat, float), np.asarray(lon, float)
    if np.any(np.abs(lat) > 90):
        raise ValueError("latitude out of range")
    cells: dict[tuple[int, int], list[int]] = {}
    for k, (a, o) in enumerate(zip(lat, lon % 360, strict=True)):
        cells.setdefault((round(a / cell), round(o / cell)), []).append(k)
    return list(cells.values())


def place_medians(values: np.ndarray, places: list[list[int]]) -> np.ndarray:
    """One value per place: the median of its rows."""
    values = np.asarray(values, float)
    return np.array([float(np.median(values[p])) for p in places])


def group_of(row: dict, strength: dict[str, str] | None) -> str:
    """The group a measurement belongs to: its vetting, or for candidates "candidate <strength>"."""
    if strength is None:
        return row["vetting"]
    return f"candidate {strength.get(row['name'], 'unknown')}"


def hemisphere_surface(terr: list[dict], sign: int, strength: dict[str, str] | None) -> tuple[float, float]:
    """Surroundings' inertia and the relative inertia contrast that set the templates.

    Vetted images: confirmed images of both hemispheres (the published setting). Candidates: the median
    surroundings of that hemisphere's candidates and the contrast of its strong candidates, since the south's
    ground is more inert than the north's."""
    if strength is None:
        use = [r for r in terr if r["vetting"] == "yes"]
        con = use
    else:
        use = [r for r in terr if sign * float(r["lat"]) > 0 and float(r["ti_other"]) > 0]
        con = [r for r in use if strength.get(r["name"]) == "strong"]
    if not use or not con:
        raise SystemExit("no inertia contrasts to set the templates (see --terrain)")
    base = float(np.median([float(r["ti_other"]) for r in use]))
    fine = float(-np.median([float(r["difference"]) / float(r["ti_other"]) for r in con]))
    return base, fine


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seasons", type=Path, default=Path("data/results/themis_seasons.csv"))
    ap.add_argument("--terrain", type=Path, default=Path("data/results/terrain_ti_inside_outside.csv"))
    ap.add_argument("--out", type=Path, default=Path("data/results/season_signature.json"))
    ap.add_argument("--min-px", type=int, default=20, help="fewest THEMIS pixels on brain terrain per image")
    ap.add_argument("--strength", type=Path, default=None,
                    help="candidate_sites.csv: group unvetted candidates by strength, templates per hemisphere "
                         "(with --terrain data/results/terrain_ti_candidates.csv)")
    ap.add_argument("--per-place", action="store_true",
                    help="one value per place (0.1 deg cells; median of its images) before medians and fits")
    args = ap.parse_args()
    strength = None
    if args.strength is not None:
        with open(args.strength, newline="") as fh:
            strength = {r["name"]: r["strength"] for r in csv.DictReader(fh)}
    with open(args.seasons, newline="") as fh:
        rows = [r for r in csv.DictReader(fh) if int(r["px_brain"]) >= args.min_px]
    with open(args.terrain, newline="") as fh:
        terr = list(csv.DictReader(fh))
    # with --strength the templates are set per hemisphere ("surface"), so there is no single value
    base_ti, fine = hemisphere_surface(terr, 1, None) if strength is None else (None, None)
    out: dict = {"base_ti": base_ti, "fine_fraction": fine, "ice_ti": 2000.0, "min_px": args.min_px,
                 "per_place": args.per_place,
                 "hemispheres": {}, "surface": {}}
    for hemi, sign in (("north", 1), ("south", -1)):
        hr = [r for r in rows if sign * float(r["lat"]) > 0]
        if len(hr) < 20:
            continue
        if strength is not None:
            base_ti, fine = hemisphere_surface(terr, sign, strength)
        out["surface"][hemi] = {"base_ti": base_ti, "fine_fraction": fine}
        la = np.array([abs(float(r["lat"])) for r in hr])
        lats = sign * np.arange(np.floor(la.min()), np.ceil(la.max()) + 2.5, 2.5)
        lats = np.sort(lats)
        tm = model_templates(lats, base_ti, fine, ICE_DEPTHS)
        pred = [tm["value"](float(r["lat"]), float(r["ls"]), float(r["local_time"])) for r in hr]
        res: dict = {}
        for v in VETTED_GROUPS if strength is None else CANDIDATE_GROUPS:
            idx = [k for k, r in enumerate(hr) if group_of(r, strength) == v]
            if len(idx) < 20:
                continue
            meas = np.array([float(hr[k]["difference"]) for k in idx])
            lat_i = np.array([float(hr[k]["lat"]) for k in idx])
            lon_i = np.array([float(hr[k]["lon"]) for k in idx])
            # with --per-place every fit and median runs over places, each the median of its images
            pl = place_index(lat_i, lon_i) if args.per_place else [[j] for j in range(len(idx))]
            meas_fit = place_medians(meas, pl)
            entry = {"n_images": len(idx), "n_sites": len({hr[k]["name"] for k in idx}),
                     "n_places": len(place_index(lat_i, lon_i)),
                     "median_difference": float(np.median(meas_fit)), "templates": {}}
            for name in tm["names"]:
                t = place_medians(np.array([pred[k][name] for k in idx]), pl)
                entry["templates"][name] = {**fit_template(meas_fit, t), "template_median": float(np.median(t))}
            groups: dict = {}
            for k in idx:
                groups.setdefault(group_key(float(hr[k]["ls"]), float(hr[k]["local_time"])), []).append(k)
            rng = np.random.default_rng(0)
            gm, ge, gt, glist = [], [], {n: [] for n in tm["names"]}, []
            for key in sorted(groups):
                g = groups[key]
                if len(g) < 10:
                    continue
                gpl = (place_index(np.array([float(hr[k]["lat"]) for k in g]),
                                   np.array([float(hr[k]["lon"]) for k in g]))
                       if args.per_place else [[j] for j in range(len(g))])
                if len(gpl) < 5:
                    continue
                m = place_medians(np.array([float(hr[k]["difference"]) for k in g]), gpl)
                boot = np.median(m[rng.integers(0, m.size, (2000, m.size))], axis=1)
                lo, hi = np.percentile(boot, [16, 84])
                gm.append(float(np.median(m)))
                ge.append(max((hi - lo) / 2, 0.02))
                tmed = {n: float(np.median(place_medians(np.array([pred[k][n] for k in g]), gpl)))
                        for n in tm["names"]}
                for n in tm["names"]:
                    gt[n].append(tmed[n])
                glist.append({"time": key[0], "ls": [key[1], key[1] + 90], "n": len(g), "n_places": len(gpl),
                              "median": gm[-1],
                              "interval_68": [float(lo), float(hi)], "templates": tmed})
            entry["groups"] = glist
            if len(gm) >= 3:
                entry["group_chi2"] = {n: group_chi2(np.array(gm), np.array(ge), np.array(gt[n]))
                                       for n in tm["names"]}
            edges = np.arange(0, 361, 45)
            ls = np.array([float(hr[k]["ls"]) for k in idx])
            entry["by_season"] = [{"ls": [int(a), int(b)], "n": int(((ls >= a) & (ls < b)).sum()),
                                   "median": float(np.median(meas[(ls >= a) & (ls < b)]))
                                   if ((ls >= a) & (ls < b)).sum() >= 5 else None}
                                  for a, b in zip(edges[:-1], edges[1:], strict=True)]
            res[v] = entry
        out["hemispheres"][hemi] = res
        for v, e in res.items():
            best = max(e["templates"].items(), key=lambda kv: kv[1]["r2"])
            print(f"{hemi} {v}: {e['n_images']} images at {e['n_sites']} sites, median {e['median_difference']:+.2f} K;"
                  f" best {best[0]} r2 {best[1]['r2']:.3f} scale {best[1]['scale']:.2f}±{best[1]['scale_err']:.2f}")
            for g in e["groups"]:
                t = " ".join(f"{n} {x:+.2f}" for n, x in g["templates"].items())
                print(f"    {g['time']} Ls {g['ls'][0]}-{g['ls'][1]} n={g['n']} measured {g['median']:+.2f} | {t}")
            for name, c in e.get("group_chi2", {}).items():
                print(f"    {name:10s} chi2 {c['chi2']:.1f} for {c['dof']} dof, scale {c['scale']:.2f}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=1))
    print(f"wrote {args.out}")



if __name__ == "__main__":
    sys.exit(main())
