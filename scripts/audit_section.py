"""The "Audit of the THEMIS comparison" section of docs/SITES.md (called by scripts/summarize_sites.py).

Each part reads one result file and is skipped when that file is missing:
  data/results/themis_calibration.json        scripts/themis_calibration.py
  data/results/sites_brain_terrain_nightfit.csv  scripts/run_sites.py on the night-fit sites
  data/results/themis_registration.json       scripts/themis_registration.py
  data/results/terrain_ti_inside_outside.csv  scripts/terrain_thermal.py (far ring columns)
  data/results/themis_seasons.csv             scripts/themis_seasons.py (far ring columns)
  data/results/neighbour_images.json          scripts/neighbour_images.py
  data/results/surface_contrast_fit.json      scripts/surface_contrast_fit.py
  data/results/terrain_ti_candidates.csv      scripts/terrain_thermal.py on data/sites/candidate_sites_midlat.csv
  data/results/thermal_controls.json          scripts/thermal_controls.py
  data/results/season_signature_candidates.json  scripts/season_signature.py --strength
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats

NAMES = {"inertia": "lower inertia", "emissivity": "lower emissivity", "albedo": "higher albedo"}


def _read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def _num(rows: list[dict[str, str]], key: str) -> np.ndarray:
    v = np.array([float(r[key]) if r.get(key) not in (None, "") else np.nan for r in rows])
    return v[np.isfinite(v)]


def paired(rows: list[dict[str, str]], a: str, b: str) -> dict:
    """Median of a - b over rows where both are finite, the share below zero and the Wilcoxon p-value."""
    x = np.array([[float(r[a]), float(r[b])] for r in rows if r.get(a) not in (None, "", "nan")
                  and r.get(b) not in (None, "", "nan")])
    x = x[np.isfinite(x).all(axis=1)] if x.size else x.reshape(0, 2)
    if len(x) < 5:
        return {"n": len(x), "median": float("nan"), "below": float("nan"), "p": float("nan")}
    d = x[:, 0] - x[:, 1]
    return {"n": len(d), "median": float(np.median(d)), "below": float((d < 0).mean()),
            "p": float(stats.wilcoxon(d).pvalue) if np.any(d != 0) else 1.0}


def calibration_lines(path: Path) -> list[str]:
    c = json.loads(path.read_text())
    clear = c["cases"]["clear"]
    dusty = next(v for k, v in c["cases"].items() if k != "clear")
    r = c["ti_ratio_this_model_to_mosaic"]
    rows = [f"| {'before dawn' if g['time'] == 'dawn' else 'after dusk'} | {g['ls'][0]}-{g['ls'][1]} | {g['n']} | "
            f"{g['median']:+.1f} | {g['mad_sigma']:.1f} |" for g in clear["groups"]]
    return [
        "### The model's absolute night temperature",
        "",
        "`scripts/themis_calibration.py` runs the model at each site with that site's albedo and the inertia map's "
        "value for the ground around brain terrain, and compares it with THEMIS's temperature of that ground in "
        f"each night image ({clear['all']['n']} images at {c['sites']} sites; measured minus model, K, clear sky):",
        "",
        "| Night | Ls | images | median | scatter (MAD σ) |",
        "| --- | --- | --- | --- | --- |",
        *rows,
        "",
        f"Overall {clear['all']['median']:+.1f} K with a scatter of {clear['all']['mad_sigma']:.1f} K. A dusty "
        f"atmosphere (τ 0.5) makes it worse ({dusty['all']['median']:+.1f} K): the model is about 10 K too warm "
        "at night against THEMIS with the mosaic's inertia, in every season. The mosaic was made with KRC "
        "(Fergason et al. 2006), whose atmosphere, layering and emissivity differ from this model's. Fitted to the "
        "nights, this model needs an inertia of "
        f"{r['median']:.2f} ({r['p16_p84'][0]:.2f}-{r['p16_p84'][1]:.2f}) times the mosaic's at the same "
        f"{r['sites']} sites (`data/results/site_ti_from_nights.csv`). Contrasts between brain terrain and its "
        "surroundings are differences within one image and do not depend on this offset; absolute model "
        "temperatures do.",
        "",
    ]


def nightfit_lines(mosaic: list[dict[str, str]], night: list[dict[str, str]], labels: dict[str, str]) -> list[str]:
    fitted = {r["name"] for r in night}
    key = {(r["name"], r["obliquity"], r["ls_perihelion"]): r for r in mosaic}
    lines = ["| Obliquity | Perihelion | Ice within 1 m, mosaic → night fit | 250 K crossings at 2 cm | "
             "mean surface, night fit minus mosaic (K) |", "| --- | --- | --- | --- | --- |"]
    for obl, lsp in sorted({(float(r["obliquity"]), float(r["ls_perihelion"])) for r in night}):
        sel = [r for r in night if float(r["obliquity"]) == obl and float(r["ls_perihelion"]) == lsp
               and labels.get(r["name"]) == "yes" and (r["name"], r["obliquity"], r["ls_perihelion"]) in key]
        if not sel:
            continue
        base = [key[(r["name"], r["obliquity"], r["ls_perihelion"])] for r in sel]

        def ice(rows: list[dict[str, str]]) -> float:
            return 100 * float(np.mean([np.nan_to_num(float(r["ice_table_m"]), nan=99.0) <= 1.0 for r in rows]))

        def cyc(rows: list[dict[str, str]]) -> float:
            return 100 * float(np.mean([float(r["cycles_250"]) > 0 for r in rows]))

        dmean = np.median([float(a["surface_mean_K"]) - float(b["surface_mean_K"])
                           for a, b in zip(sel, base, strict=True)])
        lines.append(f"| {obl:g}° | Ls {lsp:g} | {ice(base):.0f}% → {ice(sel):.0f}% | {cyc(base):.0f}% → "
                     f"{cyc(sel):.0f}% | {dmean:+.1f} |")
    return [
        f"`scripts/run_sites.py` on the {len(fitted)} sites with a night fit "
        "(`data/sites/brain_terrain_sites_nightfit.csv`, written by `themis_calibration.py`), confirmed sites:",
        "",
        *lines,
        "",
        "With the inertia that matches THEMIS's nights the ground is colder, ice is stable nearer the surface at "
        "more sites, and fewer sites cross 250 K at 2 cm. Which inertia is right for this model is a calibration "
        "question that the mosaic alone cannot settle: the freeze-thaw shares in the tables above depend on it.",
        "",
    ]


def registration_lines(path: Path) -> list[str]:
    r = json.loads(path.read_text())
    prof = " · ".join(f"{p['shift_px'] * 100:g} m {p['median']:+.2f}" for p in r["profile"])
    d = r["by_direction_le_2px"]
    best = min(d, key=d.get)
    return [
        "### Is the cold tied to the mask?",
        "",
        "`scripts/themis_registration.py` moves the HiRISE mask over each THEMIS night image by 1 to 32 pixels "
        f"(100 m each) in eight directions ({r['images']} confirmed images; brain terrain minus rest, K, median): "
        f"{prof}.",
        "",
        "The contrast falls to a third at 1.6 km and to nothing at 3.2 km: it belongs to the patches of brain "
        "terrain, at the scale of the patches, and is not a regional gradient across the image. Within 2 pixels "
        f"the coldest offset is ({best.replace(',', ', ')}) px at {d[best]:+.2f} K against {d['0,0']:+.2f} K "
        "unshifted, a possible registration error of one or two THEMIS pixels that changes the contrast by "
        f"{abs(d[best] - d['0,0']):.2f} K.",
        "",
    ]


def far_lines(terrain: list[dict[str, str]], seasons: list[dict[str, str]], min_px: int) -> list[str]:
    lines = ["| Images | n | TI brain − rest | brain − 2-6 km ring | rest − ring | "
             "night K: brain − rest | brain − ring | rest − ring |",
             "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for v, label in (("yes", "confirmed"), ("maybe", "maybe"), ("no", "rejected")):
        t = [r for r in terrain if r["vetting"] == v and int(r.get("far_px") or 0) > 0]
        s = [r for r in seasons if r["vetting"] == v and int(r["px_brain"]) >= min_px and int(r.get("px_far") or 0) > 0]
        a, b, c = paired(t, "ti_brain", "ti_other"), paired(t, "ti_brain", "ti_far_2_6km"), \
            paired(t, "ti_other", "ti_far_2_6km")
        e, f, g = paired(s, "t_brain", "t_other"), paired(s, "t_brain", "t_far_2_6km_ew"), \
            paired(s, "t_other", "t_far_2_6km_ew")
        lines.append(f"| {label} | {a['n']} / {e['n']} | {a['median']:+.1f} | {b['median']:+.1f} "
                     f"({100 * b['below']:.0f}% lower) | {c['median']:+.1f} | {e['median']:+.2f} | "
                     f"{f['median']:+.2f} | {g['median']:+.2f} |")
    return [
        "### Ground farther away",
        "",
        "Brain terrain fills much of the image it was found in, so the rest of the image is its nearest "
        "neighbourhood. `terrain_thermal.py` and `themis_seasons.py` also take a ring 2 to 6 km outside the HiRISE "
        "footprint (east and west of it for the night images, which run north-south). Medians of the differences "
        "(n: sites for inertia / night images, at least "
        f"{min_px} THEMIS pixels on brain terrain):",
        "",
        *lines,
        "",
        "The ring does not make the contrast larger: at confirmed sites the rest of the image is a little "
        "more inert than the ring, so brain terrain against the ring is smaller than against the rest of its "
        "image, and at rejected sites it reverses sign. The colder, less inert ground is the classified patches "
        "themselves, not a wider region they sit in.",
        "",
    ]


def neighbour_lines(path: Path) -> list[str]:
    nb = json.loads(path.read_text())
    lo, hi = nb["band_km"]
    rows = []
    for v, label in (("yes", "confirmed"), ("maybe", "maybe"), ("no", "rejected")):
        g = nb["groups"].get(v)
        if not g:
            continue
        b, o = g["brain_minus_neighbours"], g["other_minus_neighbours"]
        rows.append(f"| {label} | {g['sites']} / {g['neighbours']} | {g['ti_neighbours_median']:.0f} | "
                    f"{b['median']:+.1f} ({100 * b['relative']:+.1f}%, p {b['p']:.2g}) | "
                    f"{o['median']:+.1f} ({100 * o['relative']:+.1f}%, p {o['p']:.2g}) |")
    return [
        f"Farther still, `scripts/neighbour_images.py` takes the HiRISE images {lo:g} to {hi:g} km away that the "
        f"classifier searched and found empty (the nearest {nb['nearest']} per site; an image flagged anywhere is "
        "never used) and the median THEMIS inertia over each footprint:",
        "",
        "| Images | sites / neighbours | neighbours' TI | brain − neighbours | rest of image − neighbours |",
        "| --- | --- | --- | --- | --- |",
        *rows,
        "",
        "At confirmed sites brain terrain has about the inertia of the empty images around it, and it is the rest "
        "of its own image that is more inert, as against the 2-6 km ring. Brain terrain is a less inert patch "
        "within more inert ground nearby, not a region of unusually low inertia. HiRISE images are targeted, so "
        "the neighbours are not a random sample of the surroundings.",
        "",
    ]


def contrast_fit_lines(path: Path) -> list[str]:
    fit = json.loads(path.read_text())
    y = fit["fits"]["yes"]
    rows = [f"| {g['time']} | {g['ls'][0]}-{g['ls'][1]} | {g['n']} | {g['median']:+.2f} ± {g['error']:.2f} | "
            + " | ".join(f"{g['templates'][k]:+.2f}" for k in ("inertia", "emissivity", "albedo")) + " |"
            for g in y["groups"]]
    subs = {"+".join(s["templates"]): s for s in y["subsets"]}
    one = [f"{NAMES[k]} alone χ² {subs[k]['chi2']:.0f}" for k in ("inertia", "emissivity", "albedo")]
    lo, hi = y["bound_with_inertia_2sigma"]["emissivity"]
    alo, ahi = y["bound_with_inertia_2sigma"]["albedo"]
    no = fit["fits"].get("no")
    no_text = ""
    if no:
        ni = next(s for s in no["subsets"] if s["templates"] == ["inertia"])
        no_text = (f" Rejected images ({sum(g['n'] for g in no['groups'])} in {len(no['groups'])} groups) give an "
                   f"inertia amplitude of {ni['amplitude']['inertia']:.2f} ± {ni['error']['inertia']:.2f}.")
    return [
        "### Inertia, emissivity or albedo?",
        "",
        "At night a less inert surface and a less emissive one both read colder in band 9, so night images alone "
        "cannot tell them apart. `scripts/surface_contrast_fit.py` adds THEMIS day images (`themis_seasons.py "
        "--day`, sun at least 15° up) and fits the median contrast in each part of the sol and Ls quarter with "
        f"templates from the model (surroundings TI {fit['base_ti']:.0f}, albedo {fit['base_albedo']:.2f}): "
        f"{fit['units']['inertia']}, {fit['units']['emissivity']} (through the Planck function at the model "
        f"temperature), {fit['units']['albedo']}. Confirmed images, northern sites, K:",
        "",
        "| Part of sol | Ls | images | measured | inertia | emissivity | albedo |",
        "| --- | --- | --- | --- | --- | --- | --- |",
        *rows,
        "",
        f"One template at a time ({y['dof'] + 2} degrees of freedom): " + "; ".join(one) + ". Lower inertia alone "
        f"fits every part of the sol with an amplitude of {subs['inertia']['amplitude']['inertia']:.2f} ± "
        f"{subs['inertia']['error']['inertia']:.2f} (a {fit['units']['inertia'].split('%')[0]}% contrast times that: "
        "about 3% lower inertia). Emissivity or albedo alone cannot give the near-zero mornings and afternoons "
        "together with the cold evenings. With inertia free, a lower 12.6 µm emissivity is allowed only between "
        f"{lo:+.2f}% and {hi:+.2f}% (2σ; positive is lower), and albedo higher by {alo / 100:+.4f} to "
        f"{ahi / 100:+.4f}. All three together are degenerate (emissivity and albedo trade off with amplitudes of "
        "several units and opposite signs) and are not read." + no_text,
        "",
    ]


def candidate_lines(cand: list[dict[str, str]], vetted: list[dict[str, str]]) -> list[str]:
    def diff(rows: list[dict[str, str]]) -> np.ndarray:
        return np.array([float(r["ti_brain"]) - float(r["ti_other"]) for r in rows
                         if r.get("ti_brain") not in (None, "", "nan") and r.get("ti_other") not in (None, "", "nan")
                         and np.isfinite(float(r["ti_brain"])) and np.isfinite(float(r["ti_other"]))])

    def rel(rows: list[dict[str, str]]) -> np.ndarray:
        x = [(float(r["ti_brain"]) - float(r["ti_other"])) / float(r["ti_other"]) for r in rows
             if r.get("ti_brain") not in (None, "", "nan") and r.get("ti_other") not in (None, "", "nan")
             and float(r["ti_other"]) > 0]
        x = np.array(x)
        return x[np.isfinite(x)]

    def below(rows: list[dict[str, str]]) -> float:
        ok = [r for r in rows if r.get("ti_random_lo") not in (None, "", "nan") and r.get("ti_brain") not in
              (None, "", "nan")]
        if not ok:
            return float("nan")
        return 100 * float(np.mean([float(r["ti_brain"]) < float(r["ti_random_lo"]) for r in ok]))

    groups = []
    for hemi, sign in (("north", 1), ("south", -1)):
        for strength in ("strong", "weak", "faint"):
            groups.append((f"candidates, {hemi}, {strength}",
                           [r for r in cand if np.sign(float(r["lat"])) == sign and r.get("strength") == strength]))
    for v, label in (("yes", "confirmed"), ("no", "rejected")):
        for hemi, sign in (("north", 1), ("south", -1)):
            groups.append((f"{label}, {hemi}", [r for r in vetted if r["vetting"] == v
                                                and np.sign(float(r["lat"])) == sign]))
    lines = ["| Images | n | TI brain − rest, median | relative | lower in | below the moved mask's 2.5% |",
             "| --- | --- | --- | --- | --- | --- |"]
    for label, rows in groups:
        d = diff(rows)
        if d.size < 5:
            lines.append(f"| {label} | {d.size} | | | | |")
            continue
        lines.append(f"| {label} | {d.size} | {np.median(d):+.1f} | {100 * np.median(rel(rows)):+.1f}% | "
                     f"{100 * (d < 0).mean():.0f}% | {below(rows):.0f}% |")
    north = rel([r for r in cand if float(r["lat"]) > 0 and r.get("strength") == "strong"])
    south = rel([r for r in cand if float(r["lat"]) < 0 and r.get("strength") == "strong"])
    p = float(stats.mannwhitneyu(north, south).pvalue) if north.size >= 5 and south.size >= 5 else float("nan")
    other_n = _num([r for r in cand if float(r["lat"]) > 0], "ti_other")
    other_s = _num([r for r in cand if float(r["lat"]) < 0], "ti_other")
    lat_n = _num([r for r in cand if float(r["lat"]) > 0], "lat")
    lat_s = -_num([r for r in cand if float(r["lat"]) < 0], "lat")
    return [
        "### Candidates north and south",
        "",
        "`scripts/export_candidates.py` lists every HiRISE image the classifier flagged that no one has vetted "
        "and that has a mask (`data/sites/candidate_sites.csv`; strong: over half the valid tiles classified as "
        "brain terrain, weak: 5-50%, faint: under 5%), and those at 25-60° latitude, north and south "
        f"(`candidate_sites_midlat.csv`, {len(lat_n)} north at median {np.median(lat_n):.0f}°, {len(lat_s)} "
        f"south at median {np.median(lat_s):.0f}°). `terrain_thermal.py` measures the THEMIS inertia inside "
        "and outside their masks as for the vetted images:",
        "",
        *lines,
        "",
        f"Strong candidates north against south (relative contrast): Mann-Whitney p = {p:.2g}. The classified "
        "patches are less thermally inert than the rest of their image in both hemispheres and at every strength, "
        "by a few percent, as at confirmed sites; the southern ground around them is more inert overall (median "
        f"TI {np.median(other_s):.0f} against {np.median(other_n):.0f} in the north at the same latitude). "
        "The moved-mask test is passed less often by candidates than by confirmed images, as expected of "
        "unvetted detections. Candidates are "
        "not vetted (78% of strong ones were real when vetted in the north); in the south none has been vetted, "
        "so a southern contrast is a contrast of what the classifier picks there, brain terrain or not.",
        "",
    ]


def audit_lines(root: Path, labels: dict[str, str], min_px: int) -> list[str]:
    res = root / "data" / "results"
    out = ["", "## Audit of the THEMIS comparison", ""]
    if (res / "themis_calibration.json").exists():
        out += calibration_lines(res / "themis_calibration.json")
    if (res / "sites_brain_terrain_nightfit.csv").exists():
        out += nightfit_lines(_read(res / "sites_brain_terrain.csv"), _read(res / "sites_brain_terrain_nightfit.csv"),
                              labels)
    if (res / "themis_registration.json").exists():
        out += registration_lines(res / "themis_registration.json")
    if (res / "terrain_ti_inside_outside.csv").exists() and (res / "themis_seasons.csv").exists():
        out += far_lines(_read(res / "terrain_ti_inside_outside.csv"), _read(res / "themis_seasons.csv"), min_px)
    if (res / "neighbour_images.json").exists():
        out += neighbour_lines(res / "neighbour_images.json")
    if (res / "surface_contrast_fit.json").exists():
        out += contrast_fit_lines(res / "surface_contrast_fit.json")
    if (res / "terrain_ti_candidates.csv").exists():
        strength = {r["name"]: r["strength"] for r in _read(root / "data" / "sites" / "candidate_sites.csv")}
        cand = [{**r, "strength": strength.get(r["name"], "")} for r in _read(res / "terrain_ti_candidates.csv")]
        out += candidate_lines(cand, _read(res / "terrain_ti_inside_outside.csv"))
    if (res / "season_signature_candidates.json").exists():
        out += candidate_season_lines(res / "season_signature_candidates.json")
    if (res / "thermal_controls.json").exists():
        out += controls_lines(res / "thermal_controls.json")
    return out[:-1] if out[-1] == "" else out


def _f(x: float | None, fmt: str = ".0f") -> str:
    return "–" if x is None else format(x, fmt)


def controls_lines(path: Path) -> list[str]:
    """Control sites (scripts/thermal_controls.py): published inertia, known ice, Dundas et al. 2021 exposures."""
    r = json.loads(path.read_text())
    pub = r["published"]
    land = [e for e in pub if e["kind"] == "landing site"]

    def within(key: str) -> tuple[int, int, float]:
        ratio = [e[key] / e["published_ti"] for e in land if e.get(key)]
        good = sum(abs(x - 1) <= 0.2 for x in ratio)
        return good, len(ratio), float(np.median(ratio))

    th, te = within("themis"), within("tes_night")
    out = [
        "### Control sites: published inertia and known ice",
        "",
        "`scripts/thermal_controls.py` samples the same maps the same way (THEMIS median within 2.5 km, TES "
        "nightside and dayside 3 × 3 cells) at landing sites with published inertia, at ground with known ice, and "
        "at the new craters and scarps of Dundas et al. (2021). For Phoenix the model is run with the site's "
        "albedo and the dug soil's inertia over ice at the dug depth, and its 2 AM surface temperature (TES's "
        "night pass) is read as the inertia of uniform ground.",
        "",
        "| Site | kind | published (dataset) | THEMIS 2.5 km | TES night | TES day | source |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for e in pub:
        out.append(f"| {e['name']} | {e['kind']} | {_f(e['published_ti'])} ({e['published_dataset']}) | "
                   f"{_f(e.get('themis'))} | {_f(e.get('tes_night'))} | {_f(e.get('tes_day'))} | {e['source']} |")
    out += [
        "",
        f"At the landing sites the THEMIS mosaic is within 20% of the published value at {th[0]} of {th[1]} "
        f"(median ratio {th[2]:.2f}) and the TES nightside map at {te[0]} of {te[1]} (median ratio {te[2]:.2f}). "
        "THEMIS's stated accuracy is about 20% (Fergason et al. 2006). The misses are mosaic seams: the global "
        "mosaic joins single images whose absolute levels differ by up to about half (at Viking 1 the strip over "
        "the lander reads about 470 and the strips beside it about 300, `scripts/thermal_controls.py` windows). "
        "Absolute THEMIS mosaic values at one place "
        "are therefore uncertain by tens of percent; contrasts inside one HiRISE footprint usually lie inside "
        "one THEMIS strip, and the night temperature images (one THEMIS image each, no mosaic) give the same "
        "sign at brain terrain.",
        "",
    ]
    ph = next((e for e in pub if e.get("model_ice") is not None), None)
    if ph:
        out.append(
            f"Known shallow ice: at Phoenix (ice {100 * ph['ice_depth_m']:.1f} cm down, 2-18 cm in the trenches; dry "
            f"soil {ph['published_ti']:.0f}) the model gives an apparent night inertia of {ph['model_ice']:.0f} "
            f"({ph['model_ice_hi']:.0f} with ice at the deepest trench, {ph['model_ice_lo']:.0f} at the shallowest), "
            f"against {ph['model_dry']:.0f} for the same soil without ice, and by day (2 PM) "
            f"{_f(ph.get('model_ice_day'))} against {_f(ph.get('model_dry_day'))}: night minus day "
            f"{_f(ph['model_ice'] - ph['model_ice_day'] if ph.get('model_ice_day') else None, '+.0f')} with the ice, "
            f"none without. TES reads {ph['tes_night']:.0f} at night and {ph['tes_day']:.0f} by day "
            f"({ph['tes_night'] - ph['tes_day']:+.0f}): the night below the day and below the dry soil, the "
            "signature of ice a few centimetres down. "
            "The polar layered deposits and residual cap read "
            + " and ".join(f"{_f(e['tes_night'])}" for e in pub if e["kind"] == "polar ice")
            + " in the TES night map (published apparent values "
            + " and ".join(f"{_f(e['published_ti'])}" for e in pub if e["kind"] == "polar ice")
            + "): the map gives ice at the surface the very high values it should, higher than published at the cap."
        )
        sites = path.parents[2] / "data" / "sites" / "brain_terrain_sites.csv"
        if sites.exists():
            rows = [x for x in _read(sites) if x["vetting"] == "yes" and 30 <= abs(float(x["lat"])) <= 50]
            d = np.array([float(x["tes_ti_night"]) - float(x["tes_ti_day"]) for x in rows
                          if float(x["tes_ti_night"]) > 0 and float(x["tes_ti_day"]) > 0])
            out[-1] += (f" At the confirmed brain terrain images (30-50°, n {d.size}) TES night minus day is "
                        f"{np.median(d):+.0f} (median; {np.mean(d < -60):.0%} of them below -60): no Phoenix-like "
                        "shallow ice across the 3 km TES cells that hold brain terrain.")
        out.append("")
    ex = r["exposures"]
    out += [
        "Ice dug up by new craters (Dundas et al. 2021 Table S4; icy against ice-free craters) and ice scarps "
        "(Table S1, against ice-free craters), as median differences inside 2.5° latitude bins with a permutation "
        "p-value:",
        "",
        "| Comparison | map | n (icy / ice-free) | icy − ice-free | p |",
        "| --- | --- | --- | --- | --- |",
    ]
    names = {"themis_ti": "THEMIS 2.5 km", "tes_ti_night": "TES night", "tes_ti_day": "TES day",
             "night_minus_day": "TES night − day"}
    for label, entry in ex.items():
        for key, name in names.items():
            v = entry[key]
            out.append(f"| {label} | {name} | {v['n_a']} / {v['n_b']} | {_f(v['difference'], '+.0f')} | "
                       f"{_f(v['p'], '.2f')} |")
    sig = {round(d["ice_depth_m"], 2): d for d in r["ice_depth_signal"]}
    d0 = r["ice_depth_signal"][0]
    out += [
        "",
        f"The model at the craters' median latitude ({d0['lat']:.0f}°, albedo {d0['albedo']:.2f}, dry inertia "
        f"{d0['dry_ti']:.0f}, 2 AM) changes the apparent inertia by {sig[0.7]['excess']:+.0f} for ice 0.7 m down, "
        f"{sig[0.25]['excess']:+.0f} at 0.25 m, {sig[0.05]['excess']:+.0f} at 5 cm and {sig[0.02]['excess']:+.0f} at "
        "2 cm. The new craters bracket the ice at 0.25-0.7 m in the brain terrain band (Mars-Brain-Coral-Network "
        "docs/ICE.md), and the maps, as the model says they should, do not tell icy from ice-free craters. So the "
        "maps see ice within about 10 cm of the surface (Phoenix) and ice at the surface (the polar deposits), and "
        "nothing of ice a few decimetres down. The ice scarps' TES night − day difference "
        f"({_f(ex['ice scarps - ice-free craters']['night_minus_day']['difference'], '+.0f')}, p "
        f"{_f(ex['ice scarps - ice-free craters']['night_minus_day']['p'], '.2f')}, "
        f"{ex['ice scarps - ice-free craters']['night_minus_day']['n_bins']} latitude bins) is the only hint, and "
        f"it rests on {ex['ice scarps - ice-free craters']['night_minus_day']['n_b']} ice-free craters at their "
        "latitudes.",
        "",
    ]
    return out


def candidate_season_lines(path: Path) -> list[str]:
    """Night temperatures of unvetted candidates through the year (season_signature.py --strength)."""
    r = json.loads(path.read_text())
    per_place = bool(r.get("per_place"))

    def count(g: dict) -> str:
        return f"{g['n']} ({g['n_places']})" if per_place else str(g["n"])

    def who(g: dict) -> str:
        return f"{g['n_places']} places ({g['n']} images)" if per_place else f"{g['n']} images"

    out = [
        "### Candidates north and south through the year",
        "",
        "`scripts/themis_seasons.py` on `data/sites/candidate_sites_midlat.csv` "
        "(`data/results/themis_seasons_candidates.csv`) and `scripts/season_signature.py --strength` "
        "(`data/results/season_signature_candidates.json`). The templates use each hemisphere's own "
        "surroundings and its strong candidates' inertia contrast: "
        + "; ".join(f"{h} inertia {s['base_ti']:.0f}, {100 * s['fine_fraction']:.1f}% lower"
                    for h, s in r["surface"].items())
        + ". Strong candidates, candidate minus the rest of its image, K"
        + (" (one value per place, the median of its images in 0.1° cells, so a slope imaged many times "
           "counts once; `--per-place`):" if per_place else ":"),
        "",
        "| Hemisphere | Night | Ls | " + ("images (places)" if per_place else "images")
        + " | measured (68%) | finer surface | ice 5 cm | ice 10 cm | ice 30 cm |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    chi = []
    for hemi, groups in r["hemispheres"].items():
        e = groups.get("candidate strong")
        if not e:
            continue
        for g in e["groups"]:
            t = g["templates"]
            night = "before dawn" if g["time"] == "dawn" else "after dusk"
            out.append(f"| {hemi} | {night} | {g['ls'][0]}-{g['ls'][1]} | {count(g)} | {g['median']:+.2f} "
                       f"({g['interval_68'][0]:+.2f} to {g['interval_68'][1]:+.2f}) | {t['fine']:+.2f} | "
                       f"{t['ice_0.05']:+.2f} | {t['ice_0.1']:+.2f} | {t['ice_0.3']:+.2f} |")
        c = e.get("group_chi2", {})
        if c:
            ice = [v["chi2"] for k, v in c.items() if k.startswith("ice")]
            where = f"{e['n_places']} places" if per_place else f"{e['n_sites']} sites"
            chi.append(f"{hemi}: {e['n_images']} images at {where}, median "
                       f"{e['median_difference']:+.2f} K; finer surface χ² {c['fine']['chi2']:.1f}, ice at 2-30 cm "
                       f"{min(ice):.1f}-{max(ice):.1f} for {c['fine']['dof']} degrees of freedom (a template whose "
                       "best scale is zero scores as no contrast at all)")
    def grp(hemi: str, time: str, ls0: int) -> dict:
        e = r["hemispheres"].get(hemi, {}).get("candidate strong", {})
        return next((g for g in e.get("groups", []) if g["time"] == time and g["ls"][0] == ls0),
                    {"n": 0, "n_places": 0, "median": float("nan"), "templates": {"ice_0.3": float("nan")}})

    nd, sd = grp("north", "dusk", 180), grp("south", "dawn", 90)
    colder = [(h, sum(g["interval_68"][1] < 0 for g in gs["candidate strong"]["groups"]),
               len(gs["candidate strong"]["groups"]))
              for h, gs in r["hemispheres"].items() if gs.get("candidate strong", {}).get("groups")]
    out += [
        "",
        "Fits with one scale factor each: " + "; ".join(chi) + ".",
        "",
        "Candidates are colder than the rest of their image at night in "
        + ", ".join(f"{k} of {n} groups in the {h}" for h, k, n in colder)
        + " (a group's 68% interval wholly below zero). "
        "In the north, ice under the candidates alone fits far worse than a finer surface (ice 5-10 cm down would "
        "make them warmer after dusk in Ls 180-270, where "
        f"{who(nd)} show them {abs(nd['median']):.2f} K colder); the finer surface does not "
        "fit every group either (the dawn group of Ls 180-270 is nearly zero). In the south the images are fewer "
        "and the difference between templates is smaller, but the shape is decisive where it matters: ice even "
        f"30 cm under the candidates alone would make them {sd['templates']['ice_0.3']:.1f} K warmer before dawn in "
        f"southern winter (Ls 90-180), and {who(sd)} show them {abs(sd['median']):.2f} K colder. "
        "This is a test of ice under the candidates and not "
        "under the ground around them: ice under both cancels in the difference.",
        "",
    ]
    return out
