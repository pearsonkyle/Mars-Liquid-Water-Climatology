"""Absolute check of the thermal model against THEMIS night temperatures at the brain terrain sites.

For every THEMIS night image in data/results/themis_seasons.csv, the measured temperature of the ground
around the brain terrain (the rest of the HiRISE image, `t_other`) is compared with the thermal model
run for that site's own surface (albedo from TES, thermal inertia of the same ground from the THEMIS
100 m mosaic, `ti_other` of scripts/terrain_thermal.py) at the image's latitude, Ls and local time,
with a clear atmosphere and with background dust (tau 0.5). The residual tells whether the model's
nights are right in absolute terms, which the relative tests in docs/SITES.md do not need but the ice
table does.

THEMIS band 9 (12.6 um) brightness temperature is compared with the model's surface temperature as if
the emissivity at 12.6 um were 1; the model's surface emissivity is 0.95 broadband. The difference this
makes at night is below 1 K (emissivity of basaltic soils near 12.6 um is 0.97-0.99).

It also finds, per site, the inertia this model needs to reproduce the measured nights (median over the
site's images): the THEMIS mosaic's inertia comes from the KRC model (Kieffer 2013) with its atmosphere,
so it is the right input to KRC, not necessarily to this model. data/results/site_ti_from_nights.csv.

Usage:
  python scripts/themis_calibration.py --out data/results/themis_calibration.json
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

from marsclimate.dust import Dust
from marsclimate.orbit import SOL_SECONDS, Orbit
from marsclimate.thermal import Column, run_model

sys.path.insert(0, str(Path(__file__).resolve().parent))
from season_signature import group_key, value_at  # noqa: E402

DUST_TAU = 0.5
TI_GRID = np.geomspace(40, 1200, 16)


def apparent_ti_from_night(measured: float, curve: np.ndarray, grid: np.ndarray = TI_GRID) -> float:
    """Inertia of uniform ground that the model makes as warm as `measured` (NaN outside the grid)."""
    top = int(np.argmax(curve)) + 1
    c = curve[:top]
    if top < 2 or not np.all(np.diff(c) > 0) or not c[0] <= measured <= c[-1]:
        return float("nan")
    return float(np.exp(np.interp(measured, c, np.log(grid[:top]))))


def site_model(lat: np.ndarray, albedo: np.ndarray, ti: np.ndarray, tau: float, years: int = 3,
               steps_per_sol: int = 48) -> tuple[np.ndarray, np.ndarray, int]:
    """Surface temperature series (steps, sites) and Ls per sol, today's orbit."""
    orbit = Orbit(obliquity=25.19, ls_perihelion=251.0)
    col = Column(latitude_deg=lat, albedo=albedo, thermal_inertia=ti, dust=Dust(tau) if tau > 0 else None)
    res = run_model(orbit, col, years=years, steps_per_sol=steps_per_sol, record_surface=True)
    n_sols = res.surface_series.shape[0] // steps_per_sol
    return res.surface_series, orbit.ls_at(np.arange(n_sols) * SOL_SECONDS), steps_per_sol


def summarize(resid: np.ndarray, keys: list[tuple[str, int]]) -> dict:
    """Median and robust scatter of residuals, overall and per (dawn/dusk, Ls quarter) group of 10 or more."""
    def stats(x: np.ndarray) -> dict:
        med = float(np.median(x))
        return {"n": int(x.size), "median": med, "mad_sigma": float(1.4826 * np.median(np.abs(x - med)))}

    out = {"all": stats(resid), "groups": []}
    for key in sorted(set(keys)):
        sel = np.array([k == key for k in keys])
        if sel.sum() >= 10:
            out["groups"].append({"time": key[0], "ls": [key[1], key[1] + 90], **stats(resid[sel])})
    return out


NIGHT_FIT_SOURCE = "fitted to THEMIS nights with this model"


def night_fit_sites(sites: list[dict], fits: list[dict]) -> list[dict]:
    """The sites with a night fit, their thermal_inertia replaced by the inertia this model needs."""
    fit = {r["name"]: r["ti_this_model"] for r in fits}
    return [{**r, "thermal_inertia": fit[r["name"]], "ti_source": NIGHT_FIT_SOURCE} for r in sites if r["name"] in fit]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seasons", type=Path, default=Path("data/results/themis_seasons.csv"))
    ap.add_argument("--terrain", type=Path, default=Path("data/results/terrain_ti_inside_outside.csv"))
    ap.add_argument("--sites", type=Path, default=Path("data/sites/brain_terrain_sites.csv"))
    ap.add_argument("--out", type=Path, default=Path("data/results/themis_calibration.json"))
    ap.add_argument("--fit-out", type=Path, default=Path("data/results/site_ti_from_nights.csv"))
    ap.add_argument("--sites-out", type=Path, default=Path("data/sites/brain_terrain_sites_nightfit.csv"),
                    help="the sites file with each fitted site's inertia replaced (input to run_sites.py)")
    args = ap.parse_args()
    with open(args.seasons, newline="") as fh:
        rows = list(csv.DictReader(fh))
    with open(args.terrain, newline="") as fh:
        ti = {r["name"]: float(r["ti_other"]) for r in csv.DictReader(fh)}
    with open(args.sites, newline="") as fh:
        reader = csv.DictReader(fh)
        site_rows = list(reader)
        site_fields = list(reader.fieldnames or [])
    alb = {r["name"]: float(r["albedo"]) for r in site_rows}
    rows = [r for r in rows if r["name"] in ti and r["name"] in alb and np.isfinite(alb[r["name"]])]
    names = sorted({r["name"] for r in rows})
    if not names:
        raise SystemExit("no site has a THEMIS inertia, an albedo and night images")
    lat = np.array([float(next(r["lat"] for r in rows if r["name"] == n)) for n in names])
    a = np.clip(np.array([alb[n] for n in names]), 0.05, 0.5)
    t = np.clip(np.array([ti[n] for n in names]), 30, 2500)
    col = {n: k for k, n in enumerate(names)}
    out: dict = {"sites": len(names), "images": len(rows), "cases": {}}
    meas = np.array([float(r["t_other"]) for r in rows])
    keys = [group_key(float(r["ls"]), float(r["local_time"])) for r in rows]
    for label, tau in (("clear", 0.0), (f"dust_tau_{DUST_TAU:g}", DUST_TAU)):
        series, ls_sol, sps = site_model(lat, a, t, tau)
        model = np.array([value_at(series, ls_sol, sps, float(r["ls"]), float(r["local_time"]))[col[r["name"]]]
                          for r in rows])
        s = summarize(meas - model, keys)
        out["cases"][label] = s
        print(f"{label}: measured - model median {s['all']['median']:+.2f} K, scatter {s['all']['mad_sigma']:.2f} K "
              f"({s['all']['n']} images)")
        for g in s["groups"]:
            ls0, ls1 = g["ls"]
            print(f"    {g['time']} Ls {ls0}-{ls1}: {g['median']:+.2f} ± {g['mad_sigma']:.2f} (n={g['n']})")
    # the inertia our model needs to match each night, per site (clear atmosphere)
    ng = TI_GRID.size
    series, ls_sol, sps = site_model(np.repeat(lat, ng), np.repeat(a, ng), np.tile(TI_GRID, len(names)), 0.0)
    per: dict[str, list[float]] = {n: [] for n in names}
    for r in rows:
        k = col[r["name"]]
        curve = value_at(series, ls_sol, sps, float(r["ls"]), float(r["local_time"]))[k * ng:(k + 1) * ng]
        per[r["name"]].append(apparent_ti_from_night(float(r["t_other"]), curve))
    fit_rows = []
    for n in names:
        v = np.array(per[n])
        v = v[np.isfinite(v)]
        if v.size:
            fit_rows.append({"name": n, "lat": f"{lat[col[n]]:.4f}", "ti_themis_mosaic": f"{t[col[n]]:.0f}",
                             "ti_this_model": f"{np.median(v):.0f}", "n_images": v.size,
                             "spread_16_84": f"{np.percentile(v, 16):.0f}-{np.percentile(v, 84):.0f}"})
    ratio = np.array([float(r["ti_this_model"]) / float(r["ti_themis_mosaic"]) for r in fit_rows])
    out["ti_ratio_this_model_to_mosaic"] = {"median": float(np.median(ratio)),
                                            "p16_p84": [float(x) for x in np.percentile(ratio, [16, 84])],
                                            "sites": len(fit_rows)}
    print(f"inertia this model needs / THEMIS mosaic inertia: median {np.median(ratio):.2f} "
          f"({np.percentile(ratio, 16):.2f}-{np.percentile(ratio, 84):.2f}) over {len(fit_rows)} sites")
    with open(args.fit_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(fit_rows[0]))
        w.writeheader()
        w.writerows(fit_rows)
    with open(args.sites_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=site_fields)
        w.writeheader()
        w.writerows(night_fit_sites(site_rows, fit_rows))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=1))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    sys.exit(main())
