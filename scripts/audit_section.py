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
    return out[:-1] if out[-1] == "" else out
