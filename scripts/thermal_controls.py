"""Control sites for the thermal inertia maps: do they give the published values, and does known ice show?

The brain terrain results (docs/SITES.md) rest on the THEMIS 100 m inertia mosaic and the TES nightside map
(Putzig & Mellon 2007), sampled by scripts/fetch_site_thermal.py. This script samples the same maps, the
same way, at places whose inertia or ice is known independently:

  * landing sites with published orbital and in-situ inertia (data/sites/thermal_controls_published.csv);
  * ground with known ice: Phoenix (ice 2-18 cm down, dug), the north polar layered deposits and residual
    cap (ice at the surface);
  * the ice exposures of Dundas et al. (2021, USGS data release, Tables S1 and S4): new craters that dug up
    ice and new craters that did not, and ice scarps, compared at the same latitude.

For each published site it also runs the thermal model (marsclimate.thermal, via scripts/ice_signature.py)
with the site's albedo and published dry inertia, with and without ice at the known depth, and converts the
2 AM surface temperature (TES's night pass) into the apparent inertia a uniform-ground fit would report.

Usage:
  python scripts/thermal_controls.py --dundas ../Mars-Brain-Coral-Network/story/data/dundas2021
Writes data/results/thermal_controls.csv (one row per site) and data/results/thermal_controls.json.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_site_thermal import (  # noqa: E402
    THEMIS_PPD,
    WINDOW_DEG,
    albedo_map,
    get_map,
    ring_medians,
    tes_at,
    tes_global,
)
from ice_signature import TI_GRID, apparent_ti, night_temperatures  # noqa: E402

_ICY = {"Yes": "icy", "Yes (CTX)": "icy", "Probable": "possible", "Possible": "possible", "No": "no"}
_SCARP = {"C": "icy", "CM": "icy", "P": "possible", "L": "possible"}
ICE_TI = 2000.0


def _float(v: str | None) -> float:
    try:
        return float(v) if v not in (None, "", "x", ".") else float("nan")
    except ValueError:
        return float("nan")


def read_published(path: Path) -> list[dict]:
    """The published control sites; fails clearly on a missing column or a value out of range."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    need = {"name", "kind", "lat", "lon", "published_ti"}
    if not rows or not need <= set(rows[0]):
        raise SystemExit(f"{path}: needs columns {sorted(need)}")
    out = []
    for r in rows:
        lat, lon, ti = _float(r["lat"]), _float(r["lon"]), _float(r["published_ti"])
        if not (-90 <= lat <= 90 and -360 <= lon <= 360 and 10 <= ti <= 5000):
            raise SystemExit(f"{path}: {r['name']} has lat, lon or inertia out of range")
        depth = _float(r.get("ice_depth_m"))
        if np.isfinite(depth) and not 0 <= depth <= 10:
            raise SystemExit(f"{path}: {r['name']} has an ice depth outside 0-10 m")
        out.append({**r, "lat": lat, "lon": lon % 360.0, "status": "published"})
    return out


def read_dundas(folder: Path) -> list[dict]:
    """Ice scarps (Table S1) and new craters poleward of 35 degrees (Table S4) of Dundas et al. 2021."""
    rows = []
    for fname, kind, col, mapping in (("TableS1_final.csv", "ice scarp", "Status", _SCARP),
                                      ("TableS4_final.csv", "new crater", "Ice exposure?", _ICY)):
        with open(folder / fname, newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                key = r[col].strip()
                if key not in mapping:
                    raise SystemExit(f"{folder / fname}: unexpected {col} '{key}' at {r['Site ID']}")
                lat, lon = _float(r["Latitude"]), _float(r["Longitude"])
                if not (-90 <= lat <= 90 and -360 <= lon <= 360):
                    raise SystemExit(f"{folder / fname}: {r['Site ID']} has lat or lon out of range")
                rows.append({"name": r["Site ID"].strip(), "kind": kind, "status": mapping[key],
                             "lat": lat, "lon": lon % 360.0, "source": "Dundas et al. 2021"})
    return rows


def stratified_difference(a: np.ndarray, lat_a: np.ndarray, b: np.ndarray, lat_b: np.ndarray,
                          width: float = 2.5, n_perm: int = 5000, seed: int = 0) -> dict:
    """Median difference a - b within latitude bins, weighted by the smaller count, with a permutation p-value.

    Only bins holding both groups count. The p-value shuffles the labels within each bin (two-sided)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    ka, kb = np.floor(np.abs(lat_a) / width), np.floor(np.abs(lat_b) / width)
    fa, fb = np.isfinite(a), np.isfinite(b)
    bins = sorted(set(ka[fa]) & set(kb[fb]))
    if not bins:
        return {"difference": float("nan"), "p": float("nan"), "n_a": 0, "n_b": 0, "n_bins": 0}
    groups = [(a[fa & (ka == k)], b[fb & (kb == k)]) for k in bins]
    w = np.array([min(len(x), len(y)) for x, y in groups], float)

    def stat(gs: list[tuple[np.ndarray, np.ndarray]]) -> float:
        return float(np.sum(w * np.array([np.median(x) - np.median(y) for x, y in gs])) / w.sum())

    obs = stat(groups)
    rng = np.random.default_rng(seed)
    pooled = [np.concatenate([x, y]) for x, y in groups]
    sizes = [len(x) for x, _ in groups]
    hits = 0
    for _ in range(n_perm):
        gs = []
        for v, n in zip(pooled, sizes, strict=True):
            p = rng.permutation(v)
            gs.append((p[:n], p[n:]))
        hits += abs(stat(gs)) >= abs(obs) - 1e-12
    return {"difference": obs, "p": (hits + 1) / (n_perm + 1), "n_a": int(sum(sizes)),
            "n_b": int(sum(len(y) for _, y in groups)), "n_bins": len(bins)}


def day_apparent_ti(t_hom: np.ndarray, ti_values: np.ndarray, t_obs: np.ndarray) -> np.ndarray:
    """As ice_signature.apparent_ti for a daytime observation, where the surface is cooler the higher the
    inertia: sols whose curve is not strictly decreasing over the grid are left out (NaN)."""
    out = np.full(t_obs.shape, np.nan)
    logti = np.log(ti_values)
    for k in range(t_obs.size):
        curve = t_hom[k]
        if np.all(np.diff(curve) < 0) and curve[-1] <= t_obs[k] <= curve[0]:
            out[k] = np.exp(np.interp(t_obs[k], curve[::-1], logti[::-1]))
    return out


def predicted_apparent(lat: float, albedo: float, dry_ti: float, depths: list[float], hour: float = 2.0,
                       years: int = 3) -> list[float]:
    """Median apparent inertia over the year (sols free of CO2 frost) of dry ground over ice at each depth,
    for an observation at the local hour (night: 18-06 h, day otherwise)."""
    r = night_temperatures(lat, albedo, TI_GRID, np.asarray(depths, float), dry_ti, local_hour=hour, years=years)
    invert = apparent_ti if (hour >= 18 or hour < 6) else day_apparent_ti
    out = []
    for k in range(len(depths)):
        app = invert(r["t_hom"], TI_GRID, r["t_layer"][:, k])[r["usable"]]
        app = app[np.isfinite(app)]
        out.append(float(np.median(app)) if app.size >= 10 else float("nan"))
    return out


def sample(rows: list[dict], cache: Path) -> None:
    """TES albedo, TES night and day inertia and the THEMIS 100 m median within 2.5 km, in place."""
    alb, cell, lon0, lat0 = albedo_map(cache / "tes_albedo_7410m.tif")
    tes = {}
    for side in ("night", "day"):
        f = cache / f"tes_{side}side_ti_putzig_2007.npy"
        if not f.exists():
            f.parent.mkdir(parents=True, exist_ok=True)
            np.save(f, tes_global(f"tes_{side}side_ti_putzig_2007").astype(np.float32))
        tes[side] = np.load(f)
    n_px = int(round(2 * WINDOW_DEG * THEMIS_PPD))
    for i, r in enumerate(rows):
        lat, lon = r["lat"], r["lon"]
        ar = int(np.clip((lat0 - lat) / cell, 0, alb.shape[0] - 1))
        ac = int(np.clip((((lon + 180.0) % 360.0) - 180.0 - lon0) / cell, 0, alb.shape[1] - 1))
        r["albedo"] = float(alb[ar, ac])
        r["tes_ti_night"] = tes_at(tes["night"], lat, lon)
        r["tes_ti_day"] = tes_at(tes["day"], lat, lon)
        r["themis_ti"] = float("nan")
        if abs(lat) < 70:  # the mosaic stops short of the poles
            f = cache / "controls" / f"themis_{lat:.3f}_{lon:.3f}.npy"
            if not f.exists():
                for attempt in range(3):
                    try:
                        w = get_map("thm_ti_100m_32bit", lon - WINDOW_DEG, lat - WINDOW_DEG, lon + WINDOW_DEG,
                                    lat + WINDOW_DEG, n_px, n_px)
                        break
                    except ValueError as err:  # a truncated answer from the map server
                        if attempt == 2:
                            raise
                        print(f"retry {r['name']}: {err}", flush=True)
                f.parent.mkdir(parents=True, exist_ok=True)
                np.save(f, w.astype(np.float32))
            w = np.load(f).astype(np.float64)
            w[w <= 0] = np.nan
            r["themis_ti"] = ring_medians(w, lat)[0]
        if i % 25 == 0:
            print(f"{i}/{len(rows)} {r['name']}", flush=True)


def published_checks(rows: list[dict]) -> list[dict]:
    """Measured against published values, and the model's apparent inertia with and without the known ice."""
    out = []
    for r in rows:
        if r["status"] != "published":
            continue
        ti = _float(r["published_ti"])
        e = {k: r[k] for k in ("name", "kind", "lat", "lon", "published_dataset", "source")}
        e.update(published_ti=ti, published_lo=_float(r.get("published_ti_lo")),
                 published_hi=_float(r.get("published_ti_hi")), tes_night=r["tes_ti_night"],
                 tes_day=r["tes_ti_day"], themis=r["themis_ti"], albedo=r["albedo"])
        depth = _float(r.get("ice_depth_m"))
        if r["kind"] == "known shallow ice" and np.isfinite(depth):
            lo, hi = _float(r.get("ice_depth_lo_m")), _float(r.get("ice_depth_hi_m"))
            dry, wet, shallow, deep = predicted_apparent(r["lat"], r["albedo"], ti, [5.0, depth, lo, hi])
            day_dry, day_wet = predicted_apparent(r["lat"], r["albedo"], ti, [5.0, depth], hour=14.0)
            e.update(model_dry=dry, model_ice=wet, model_ice_lo=shallow, model_ice_hi=deep, ice_depth_m=depth,
                     model_dry_day=day_dry, model_ice_day=day_wet)
        out.append(e)
    return out


def exposure_checks(rows: list[dict]) -> dict:
    """Icy against ice-free new craters, and ice scarps against ice-free craters, at the same latitude."""
    def pick(kind: str | None, status: str) -> list[dict]:
        return [r for r in rows if r.get("source") == "Dundas et al. 2021" and r["status"] == status
                and (kind is None or r["kind"] == kind)]

    out = {}
    for label, a_rows, b_rows in (("icy craters - ice-free craters", pick("new crater", "icy"),
                                   pick("new crater", "no")),
                                  ("ice scarps - ice-free craters", pick("ice scarp", "icy"),
                                   pick("new crater", "no"))):
        entry = {}
        for key in ("themis_ti", "tes_ti_night", "tes_ti_day", "night_minus_day"):
            def vals(rs: list[dict], key: str = key) -> np.ndarray:
                if key == "night_minus_day":
                    return np.array([r["tes_ti_night"] - r["tes_ti_day"] for r in rs])
                return np.array([r[key] for r in rs])

            entry[key] = stratified_difference(vals(a_rows), np.array([r["lat"] for r in a_rows]),
                                               vals(b_rows), np.array([r["lat"] for r in b_rows]))
            entry[key]["median_a"] = float(np.nanmedian(vals(a_rows))) if a_rows else float("nan")
            entry[key]["median_b"] = float(np.nanmedian(vals(b_rows))) if b_rows else float("nan")
        out[label] = entry
    return out


def ice_depth_signal(rows: list[dict]) -> list[dict]:
    """The model's apparent inertia for ice at the depths the new craters bracket (0.25 and 0.7 m, Dundas
    Table S4 with depth/diameter 0.1) and for comparison at 5 and 2 cm, at the craters' median latitude."""
    craters = [r for r in rows if r.get("source") == "Dundas et al. 2021" and r["kind"] == "new crater"
               and r["status"] in ("icy", "no") and np.isfinite(r["tes_ti_night"])]
    lat = float(np.median([abs(r["lat"]) for r in craters]))
    alb = float(np.nanmedian([r["albedo"] for r in craters]))
    dry = float(np.nanmedian([r["tes_ti_night"] for r in craters if r["status"] == "no"]))
    depths = [5.0, 0.7, 0.25, 0.05, 0.02]
    app = predicted_apparent(lat, alb, dry, depths)
    return [{"ice_depth_m": d, "lat": lat, "albedo": alb, "dry_ti": dry, "apparent_ti": a,
             "excess": a - app[0]} for d, a in zip(depths, app, strict=True)]


def _clean(x: object) -> object:
    if isinstance(x, float):
        return None if not np.isfinite(x) else round(x, 3)
    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_clean(v) for v in x]
    return x


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--published", type=Path, default=Path("data/sites/thermal_controls_published.csv"))
    ap.add_argument("--dundas", type=Path, default=Path("../Mars-Brain-Coral-Network/story/data/dundas2021"),
                    help="folder with TableS1_final.csv and TableS4_final.csv (Dundas et al. 2021)")
    ap.add_argument("--cache", type=Path, default=Path("data/thermal_maps"))
    ap.add_argument("--out", type=Path, default=Path("data/results/thermal_controls.json"))
    args = ap.parse_args()
    if not (args.dundas / "TableS4_final.csv").exists():
        raise SystemExit(f"{args.dundas}: Dundas et al. 2021 tables not found (see --dundas)")
    rows = read_published(args.published) + read_dundas(args.dundas)
    sample(rows, args.cache)
    csv_path = args.out.with_suffix(".csv")
    keys = ["name", "kind", "status", "lat", "lon", "albedo", "tes_ti_night", "tes_ti_day", "themis_ti"]
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with open(csv_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for r in rows:
            w.writerow([f"{r[k]:.4g}" if isinstance(r[k], float) else r[k] for k in keys])
    res = {"published": published_checks(rows), "exposures": exposure_checks(rows),
           "ice_depth_signal": ice_depth_signal(rows)}
    args.out.write_text(json.dumps(_clean(res), indent=1))
    for e in res["published"]:
        print(f"{e['name']:30s} published {e['published_ti']:6.0f}  THEMIS {e['themis']:6.0f}  "
              f"TES night {e['tes_night']:6.0f}  day {e['tes_day']:6.0f}")
    print(f"wrote {csv_path} and {args.out}")


if __name__ == "__main__":
    sys.exit(main())
