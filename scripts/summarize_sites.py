"""Write docs/SITES.md: measured surface properties and model results at the brain terrain images.

Reads data/sites/brain_terrain_sites.csv (scripts/fetch_site_thermal.py) and the two site runs
(scripts/run_sites.py): data/results/sites_brain_terrain.csv with each site's own albedo and thermal
inertia, and data/results/sites_brain_terrain_uniform.csv with the grids' 0.25 and 250 at the same places.

Usage: python scripts/summarize_sites.py
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit_section import audit_lines  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
BAND = (30.0, 50.0)  # absolute latitude of the comparison
MATCHED = (36.0, 44.0)  # where confirmed and rejected images overlap closely in latitude
PROPERTIES = [
    ("albedo", "TES albedo"),
    ("tes_ti_night", "TES thermal inertia, night"),
    ("tes_ti_day", "TES thermal inertia, day"),
    ("themis_ti_centre5km", "THEMIS thermal inertia, 5 km"),
]


def read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def num(rows: list[dict[str, str]], key: str) -> np.ndarray:
    return np.array([float(r[key]) if r[key] not in ("", "nan") else np.nan for r in rows])


def compare(rows: list[dict[str, str]], key: str, lo: float, hi: float) -> tuple[str, ...]:
    """Median for confirmed and rejected images within |lat| in [lo, hi], with the Mann-Whitney p-value."""
    alat = np.abs(num(rows, "lat"))
    vals = num(rows, key)
    label = np.array([r["vetting"] for r in rows])
    keep = (alat >= lo) & (alat <= hi) & np.isfinite(vals)
    yes, no = vals[keep & (label == "yes")], vals[keep & (label == "no")]
    if yes.size < 5 or no.size < 5:
        return (f"{np.median(yes):.3g}" if yes.size else "-", f"{np.median(no):.3g}" if no.size else "-",
                f"{yes.size} / {no.size}", "too few")
    p = stats.mannwhitneyu(yes, no).pvalue
    return f"{np.median(yes):.3g}", f"{np.median(no):.3g}", f"{yes.size} / {no.size}", f"{p:.2g}"


def model_table(site: list[dict[str, str]], uniform: list[dict[str, str]], labels: dict[str, str]) -> list[str]:
    lines = ["| Obliquity | Perihelion | Ice within 1 m, confirmed / rejected | same with TI 250, A 0.25 | "
             "250 K crossings at 2 cm, confirmed / rejected | same with TI 250, A 0.25 | "
             "2 cm ice peak, own minus uniform (K) |",
             "| --- | --- | --- | --- | --- | --- | --- |"]
    ukey = {(r["name"], r["obliquity"], r["ls_perihelion"]): r for r in uniform}
    cases = sorted({(float(r["obliquity"]), float(r["ls_perihelion"])) for r in site})
    for obl, lsp in cases:
        sel = [r for r in site if float(r["obliquity"]) == obl and float(r["ls_perihelion"]) == lsp
               and BAND[0] <= abs(float(r["lat"])) <= BAND[1] and labels.get(r["name"]) in ("yes", "no")]
        uni = [ukey[(r["name"], r["obliquity"], r["ls_perihelion"])] for r in sel]

        def share(rows: list[dict[str, str]], test: str, who: str) -> str:
            pick = [r for r in rows if labels[r["name"]] == who]
            if test == "ice":
                hit = [np.nan_to_num(float(r["ice_table_m"]), nan=99.0) <= 1.0 for r in pick]
            else:
                hit = [float(r["cycles_250"]) > 0 for r in pick]
            return f"{100 * np.mean(hit):.0f}%"

        dpeak = np.median([float(a["ice_2cm_max_K"]) - float(b["ice_2cm_max_K"])
                           for a, b in zip(sel, uni, strict=True)])
        season = "northern summer" if lsp == 71.0 else "southern summer, as today"
        lines.append(f"| {obl:g}° | Ls {lsp:g} ({season}) | {share(sel, 'ice', 'yes')} / {share(sel, 'ice', 'no')} | "
                     f"{share(uni, 'ice', 'yes')} / {share(uni, 'ice', 'no')} | "
                     f"{share(sel, 'cyc', 'yes')} / {share(sel, 'cyc', 'no')} | "
                     f"{share(uni, 'cyc', 'yes')} / {share(uni, 'cyc', 'no')} | {dpeak:+.1f} |")
    return lines


def _share(rows: list[dict[str, str]], labels: dict[str, str], test: str, obl: float, lsp: float, who: str) -> float:
    pick = [r for r in rows if float(r["obliquity"]) == obl and float(r["ls_perihelion"]) == lsp
            and BAND[0] <= abs(float(r["lat"])) <= BAND[1] and labels.get(r["name"]) == who]
    if not pick:
        return float("nan")
    if test == "ice":
        return 100 * float(np.mean([np.nan_to_num(float(r["ice_table_m"]), nan=99.0) <= 1.0 for r in pick]))
    return 100 * float(np.mean([float(r["cycles_250"]) > 0 for r in pick]))


def model_reading(site: list[dict[str, str]], uniform: list[dict[str, str]], labels: dict[str, str]) -> list[str]:
    """The paragraph under the model table, with its numbers taken from the same runs."""
    ti = np.median([float(r["thermal_inertia"]) for r in site])
    alb = np.median([float(r["albedo"]) for r in site])
    obls = sorted({float(r["obliquity"]) for r in site})

    def first(rows: list[dict[str, str]]) -> str:
        for o in obls:
            if _share(rows, labels, "cyc", o, 71.0, "yes") > 0:
                return f"{o:g}°"
        return "none of the obliquities run"

    own30, uni30 = _share(site, labels, "ice", 30.0, 71.0, "yes"), _share(uniform, labels, "ice", 30.0, 71.0, "yes")
    own40, uni40 = _share(site, labels, "cyc", 40.0, 71.0, "yes"), _share(uniform, labels, "cyc", 40.0, 71.0, "yes")
    rej40 = _share(site, labels, "cyc", 40.0, 71.0, "no")
    return [
        f"The measured surfaces have a median thermal inertia of {ti:.0f} and albedo {alb:.2f}, against the grid's "
        f"250 and 0.25. At 30° obliquity (northern-summer perihelion) ice is within 1 m at {own30:.0f}% of confirmed "
        f"sites with their own surface and {uni30:.0f}% with the grid's. With the dry Chamberlain & Boynton "
        "(2007) air the ice table sits near 1 m in these bands, so small changes of surface move sites across "
        "that line in both directions; which of inertia and albedo does it has not been separated. "
        "Ice 2 cm down first crosses 250 K at "
        f"{first(site)} with the sites' own surfaces and at {first(uniform)} with the grid's; at 40° "
        f"{own40:.0f}% of confirmed sites cross (rejected {rej40:.0f}%) against {uni40:.0f}% with the grid's "
        "surface, because the measured surfaces keep that ice a few kelvin cooler at its peak. Confirmed and "
        "rejected images get similar answers.",
    ]


REGIONAL_LABELS = [
    ("weh_mons", "Neutron water-equivalent hydrogen, wt% (Wilson et al. 2018)"),
    ("h2o_grs", "GRS H2O, wt% (Boynton et al. 2007)"),
    ("swim_neutron", "SWIM neutron ice consistency"),
    ("swim_radar", "SWIM radar surface power consistency"),
    ("swim_thermal", "SWIM thermal consistency"),
    ("swim_ci_0_1m", "SWIM combined ice consistency, 0-1 m"),
    ("swim_ci_1_5m", "SWIM combined ice consistency, 1-5 m"),
    ("swim_geomorph", "SWIM geomorphology consistency (circular)"),
    ("dust_index", "TES dust cover index (lower is dustier)"),
]


def inside_table(path: Path) -> tuple[list[str], dict]:
    """Brain-terrain tiles against the rest of their image (scripts/terrain_thermal.py)."""
    rows = read(path)
    lines = ["| Images | n | TI on brain terrain | rest of image | same patch moved | brain - rest (68%) | "
             "images lower | below the moved mask's 95% range | p (signed rank) |",
             "| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    facts: dict = {}
    names = {"yes": "confirmed", "maybe": "maybe", "no": "rejected (control)"}
    for v in ("yes", "maybe", "no"):
        r = [x for x in rows if x["vetting"] == v]
        if len(r) < 5:
            continue
        a, b = num(r, "ti_brain"), num(r, "ti_other")
        c = num(r, "ti_random")
        below = num(r, "ti_brain") < num(r, "ti_random_lo")
        d = a - b
        boot = np.median(d[np.random.default_rng(0).integers(0, d.size, (5000, d.size))], axis=1)
        lo, hi = np.percentile(boot, [16, 84])
        p = stats.wilcoxon(d).pvalue
        facts[v] = {"n": d.size, "d": float(np.median(d)), "rel": float(np.median(d / b) * 100),
                    "lower": float((d < 0).mean() * 100), "p": float(p), "rest": float(np.median(b)),
                    "dr": float(np.nanmedian(a - c)), "below": int(below.sum())}
        lines.append(f"| {names[v]} | {d.size} | {np.median(a):.0f} | {np.median(b):.0f} | {np.nanmedian(c):.0f} | "
                     f"{np.median(d):+.1f} ({lo:+.1f} to {hi:+.1f}) | {(d < 0).mean() * 100:.0f}% | "
                     f"{below.sum()} of {d.size} | {p:.2g} |")
    yes = num([x for x in rows if x["vetting"] == "yes"], "ti_brain") - num(
        [x for x in rows if x["vetting"] == "yes"], "ti_other")
    no = num([x for x in rows if x["vetting"] == "no"], "ti_brain") - num(
        [x for x in rows if x["vetting"] == "no"], "ti_other")
    facts["p_yes_no"] = float(stats.mannwhitneyu(yes, no).pvalue)
    return lines, facts


CRISM_FACTORS = [
    ("BD1900R2", "BD1900R2, 1.9 µm bound H2O (hydrated minerals)"),
    ("BD1900_2_if", "BD1900_2, 1.9 µm H2O, our own from the I/F cube"),
    ("BD1900R2_resid", "BD1900R2 with its albedo trend removed"),
    ("BD1900_2", "BD1900_2, 1.9 µm H2O"),
    ("BD1500_2", "BD1500_2, 1.5 µm H2O ice"),
    ("BD1435", "BD1435, CO2 ice"),
    ("D2300", "D2300, Fe/Mg-OH (phyllosilicates)"),
    ("BD2290", "BD2290, Fe/Mg-OH"),
    ("BD2210_2", "BD2210_2, Al-OH"),
    ("SINDEX2", "SINDEX2, sulfates"),
    ("BD2100_2", "BD2100_2, monohydrated sulfate"),
    ("OLINDEX3", "OLINDEX3, olivine"),
    ("LCPINDEX2", "LCPINDEX2, low-Ca pyroxene"),
    ("HCPINDEX2", "HCPINDEX2, high-Ca pyroxene"),
    ("R770", "R770, reflectance at 0.77 µm"),
]


def crism_sites(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """One row per place and factor: images of the same ground under the same CRISM observation (repeat or stereo
    HiRISE images, centres within 0.05°) are averaged into one."""
    groups: list[list[dict[str, str]]] = []
    for r in rows:
        for g in groups:
            h = g[0]
            if (h["factor"], h["vetting"], h["product"]) == (r["factor"], r["vetting"], r["product"]) and abs(
                    float(h["lat"]) - float(r["lat"])) < 0.05 and abs(float(h["lon"]) - float(r["lon"])) < 0.05:
                g.append(r)
                break
        else:
            groups.append([r])
    out = []
    for g in groups:
        m = dict(g[0])
        for k in ("inside", "around", "random", "random_lo", "random_hi", "difference"):
            m[k] = str(np.mean([float(x[k]) for x in g]))
        m["name"] = "+".join(x["name"] for x in g)
        out.append(m)
    return out


def holm(p: list[float]) -> list[float]:
    order = np.argsort(p)
    adj = np.empty(len(p))
    run = 0.0
    for i, j in enumerate(order):
        run = max(run, min(1.0, (len(p) - i) * p[j]))
        adj[j] = run
    return adj.tolist()


def crism_table(path: Path) -> tuple[list[str], dict]:
    """Summary parameters on brain-terrain tiles against the rest of their image (scripts/terrain_crism.py)."""
    rows = crism_sites(read(path))
    groups = {"yes": "confirmed", "no": "rejected (control)"}
    stats_by: dict = {}
    for v in groups:
        for f, _ in CRISM_FACTORS:
            r = [x for x in rows if x["factor"] == f and x["vetting"] == v]
            if not r:
                continue
            d = num(r, "difference")
            half = np.median((num(r, "random_hi") - num(r, "random_lo")) / 2)
            above = int((num(r, "inside") > num(r, "random_hi")).sum())
            below = int((num(r, "inside") < num(r, "random_lo")).sum())
            p = float(stats.wilcoxon(d).pvalue) if d.size >= 5 and np.any(d != 0) else float("nan")
            stats_by[(v, f)] = {"n": d.size, "d": float(np.median(d)), "half": float(half), "above": above,
                                "below": below, "p": p, "spread": float(np.median(np.abs(num(r, "around"))))}
    ps = [stats_by[("yes", f)]["p"] for f, _ in CRISM_FACTORS if ("yes", f) in stats_by]
    adj = holm(ps)
    k = 0
    for f, _ in CRISM_FACTORS:
        if ("yes", f) in stats_by:
            stats_by[("yes", f)]["p_holm"] = adj[k]
            k += 1
    lines = ["| Parameter | confirmed: brain - rest, median (places) | above / below the moved mask | p (Holm) | "
             "moved-mask half range | rejected: brain - rest (places) | above / below |",
             "| --- | --- | --- | --- | --- | --- | --- |"]
    for f, label in CRISM_FACTORS:
        y, n = stats_by.get(("yes", f)), stats_by.get(("no", f))
        if y is None:
            continue
        rej = f"{n['d']:+.1e} ({n['n']}) | {n['above']} / {n['below']}" if n else "- | -"
        lines.append(f"| {label} | {y['d']:+.1e} ({y['n']}) | {y['above']} / {y['below']} | "
                     f"{y['p']:.2g} ({y['p_holm']:.2g}) | {y['half']:.1e} | {rej} |")
    return lines, stats_by


def ice_table(path: Path) -> tuple[list[str], dict]:
    sig = json.loads(path.read_text())
    lines = ["| Ice depth (m) | apparent TI, median over the year | 5-95% over the year | analytic two-layer |",
             "| --- | --- | --- | --- |"]
    for e in sig["depths"]:
        lines.append(f"| {e['ice_depth_m']:g} | {e['apparent_ti_median']:.0f} | {e['apparent_ti_5']:.0f}-"
                     f"{e['apparent_ti_95']:.0f} | {e['analytic_two_layer']:.0f} |")
    return lines, sig


def main() -> None:
    sites = read(ROOT / "data/sites/brain_terrain_sites.csv")
    site_runs = read(ROOT / "data/results/sites_brain_terrain.csv")
    uniform_runs = read(ROOT / "data/results/sites_brain_terrain_uniform.csv")
    labels = {r["name"]: r["vetting"] for r in sites}
    n = {v: sum(r["vetting"] == v for r in sites) for v in ("yes", "maybe", "no")}
    themis = sum(r["ti_source"].startswith("THEMIS") for r in sites)
    out = [
        "# Brain terrain sites: measured surface and the model",
        "",
        "Generated by `scripts/summarize_sites.py` from `data/sites/brain_terrain_sites.csv` "
        "(`scripts/fetch_site_thermal.py`) and two runs of `scripts/run_sites.py`.",
        "",
        f"**Sites.** {len(sites)} vetted HiRISE images from Mars-Brain-Coral-Network ({n['yes']} confirmed brain "
        f"terrain, {n['maybe']} maybe, {n['no']} rejected), sampled at the image centre. Albedo is TES "
        "(Christensen et al. 2001, 7.4 km). Thermal inertia is the THEMIS quantitative mosaic (100 m, median within "
        f"2.5 km) at {themis} sites and TES nightside (Putzig & Mellon 2007, 3 km) at the rest. Elevation is the "
        "HRSC-MOLA blend at the image centre.",
        "",
        "## Do confirmed and rejected images differ in their surface?",
        "",
        "Medians for confirmed and rejected images, Mann-Whitney p-value. Thermal inertia in J m⁻² K⁻¹ s⁻½.",
        "",
        f"| Property | {BAND[0]:g}-{BAND[1]:g}° latitude: confirmed / rejected (n) | p | "
        f"{MATCHED[0]:g}-{MATCHED[1]:g}° only: confirmed / rejected (n) | p |",
        "| --- | --- | --- | --- | --- |",
    ]
    for key, name in PROPERTIES:
        a = compare(sites, key, *BAND)
        b = compare(sites, key, *MATCHED)
        out.append(f"| {name} | {a[0]} / {a[1]} ({a[2]}) | {a[3]} | {b[0]} / {b[1]} ({b[2]}) | {b[3]} |")
    out += [
        "",
        "Across 30-50° the confirmed images sit on slightly higher TES night thermal inertia (p = 0.04), but "
        "rejected images are more often at lower latitudes. Where the two overlap in latitude (36-44°) the "
        "thermal inertia difference is gone (THEMIS p = 0.96, TES night p = 0.55), and the two small differences "
        "left (TES day and albedo, p of 0.02-0.04 among eight tests) point the other way. At 100 m to 3 km, "
        "thermal inertia and albedo do not pick brain terrain out from its neighbours; they follow latitude. "
        "Brain terrain ridges are tens of metres apart, so a 100 m THEMIS pixel averages several of them.",
        "",
        "## The model with each site's own surface",
        "",
        f"Sites at {BAND[0]:g}-{BAND[1]:g}° latitude; the vapour column scales with obliquity and with each site's "
        "surface pressure. \"Crossings\" means ice 2 cm down crosses 250 K at least once a year where the equilibrium "
        "ice table is within 1 m (the rule of the band totals).",
        "",
        *model_table(site_runs, uniform_runs, labels),
        "",
        *model_reading(site_runs, uniform_runs, labels),
    ]
    terrain = ROOT / "data/results/terrain_ti_inside_outside.csv"
    signature = ROOT / "data/results/ice_signature.json"
    if terrain.exists() and signature.exists():
        tab, f = inside_table(terrain)
        itab, sig = ice_table(signature)
        by = {e["ice_depth_m"]: e for e in sig["depths"]}
        y, no = f["yes"], f["no"]
        out += [
            "",
            "## Brain terrain against the rest of its own image",
            "",
            "`scripts/terrain_thermal.py` places each tile of the brain terrain classifier's mask (512 × 512 HiRISE "
            "pixels, 128-256 m) on the ground from the image's PDS label, keeps tiles with image data, and averages "
            "THEMIS 100 m thermal inertia over each. It compares the brain-terrain tiles with the rest of the same "
            "image, so latitude, host landform, season of the mosaic and processing are shared. The same mask moved "
            "to random places in the image (shape and clumping kept) is a second comparison. In the rejected images, "
            "the flagged tiles are the classifier's mistakes, so their difference shows what the texture alone does.",
            "",
            *tab,
            "",
            f"On the confirmed images, brain terrain reads {abs(y['d']):.0f} units ({abs(y['rel']):.1f}%) lower than "
            f"the rest of its image, and lower in {y['lower']:.0f}% of them. Against the same mask moved elsewhere in "
            f"the image it reads {y['dr']:+.0f} (the moved mask itself reads like the rest of the image). Image by "
            "image, the brain terrain sits below the 2.5-97.5% range of 200 moved "
            f"masks in {y['below']} of {y['n']} confirmed images (about 2-3 by chance) against {no['below']} of "
            f"{no['n']} rejected ones. The rejected images show {no['d']:+.0f} overall, and the two groups differ "
            f"(Mann-Whitney p = {f['p_yes_no']:.2g}; matched in 2.5° latitude bins the group difference weakens "
            "to p of about 0.05, while the in-image test needs no matching). "
            "So brain terrain is slightly less thermally inert than the "
            "ground next to it, beyond what the classifier's errors produce. That fits finer or less indurated "
            "material on the brain terrain surface, or rockier, steeper ground elsewhere in the image (crater rims, "
            "scarps, the margins of the host landform). It is a few percent, and THEMIS pixels still average "
            "several ridges.",
            "",
            "## What buried ice would do to that number",
            "",
            f"`scripts/ice_signature.py` runs the thermal model at {sig['lat']:g}° with the sites' median surface "
            f"(albedo {sig['albedo']:g}, thermal inertia {sig['dry_ti']:g}) over ice-cemented ground (TI "
            f"{sig['ice_ti']:g}) at each depth. It reads each 4 AM surface temperature as the uniform ground that "
            "would be as warm on the same sol: that is how a night-time inertia is derived. The analytic column is "
            "the surface admittance of a layer over a half-space for the diurnal wave (`tests/test_ice_signature.py` "
            "checks the model against it).",
            "",
            *itab,
            "",
            f"Ice within 1-2 cm would raise the apparent inertia by {by[0.02]['excess_median']:+.0f} to "
            f"{by[0.01]['excess_median']:+.0f}. Ice about two diurnal skin depths down (5 cm) lowers it "
            f"({by[0.05]['excess_median']:+.0f}), because the heat it returns arrives out of phase with the night; at "
            f"10 cm the change is {by[0.1]['excess_median']:+.0f}, and from 20 cm down it is within "
            f"{abs(by[0.2]['excess_median']):.0f}. The measured contrast ({y['d']:+.0f}) therefore rules out ice "
            "within 2 cm under brain terrain where the ground around it has none. It does not rule out ice 5-10 cm "
            "down under brain terrain alone, which would give a contrast of the same sign and size; a finer surface "
            "gives the same. One night-time inertia map cannot tell these apart, and it sees nothing of ice deeper "
            "than about 20 cm. Ice and a finer surface change the night differently through the year; the next "
            "section tests that with THEMIS night temperatures.",
        ]
    crism = ROOT / "data/results/terrain_crism_inside_outside.csv"
    coverage = ROOT / "data/results/crism_coverage.csv"
    if crism.exists() and coverage.exists():
        ctab, cs = crism_table(crism)
        cov = read(coverage)
        n_img = {v: len({r["image_id"] for r in cov if r["vetting"] == v}) for v in ("yes", "maybe", "no")}
        y = cs[("yes", "BD1900R2")]
        yi = cs[("yes", "BD1900_2_if")]
        out += [
            "",
            "## Composition: CRISM on brain terrain against the rest of its own image",
            "",
            "`scripts/terrain_crism.py` does the same with CRISM. PDS ODE lists the map-projected targeted CRISM "
            "observations (MTRDR: TER-corrected I/F at 18 m, or 36 m for HRL, with the Viviano-Beck et al. 2014 "
            "summary parameters) that cover at least a tenth of each vetted HiRISE image: "
            f"{n_img['yes']} confirmed, {n_img['maybe']} maybe and {n_img['no']} rejected images out of 287 "
            "(`data/results/crism_coverage.csv`). The script reads the refined summary parameters (SR) band by band, "
            "averages each over every classifier tile (about 50 CRISM pixels in a 128 m tile at 18 m), and "
            "compares brain-terrain tiles with the image's other tiles and with the mask moved elsewhere in the "
            "image (200 moves). Images of the same ground under the same CRISM observation count once (places). "
            "The 1.9 µm band is also computed here from the I/F cube (BD1900_2, our own); "
            "`BD1900R2_resid` removes the band's linear trend with brightness (R770) across the image's tiles, "
            "because dust carries adsorbed water.",
            "",
            *ctab,
            "",
            "Band depths are fractions (0.001 = 0.1%). \"Above / below\": places where the brain terrain falls outside "
            "the 2.5-97.5% range of the moved masks (about 1 in 20 by chance in each direction). p: Wilcoxon signed "
            "rank over the confirmed places, Holm-corrected over the parameters in the table.",
            "",
            f"Brain terrain is not more hydrated than the ground around it. The 1.9 µm bound-water band reads "
            f"{y['d']:+.1e} under brain terrain relative to the rest of the image ({y['above']} of {y['n']} places "
            f"above the moved mask's range, {y['below']} below), and our own 1.9 µm band from the I/F cube "
            f"{yi['d']:+.1e} ({yi['above']} above, {yi['below']} below): if anything slightly less, and nothing "
            "survives the correction for the number of parameters. The moved-mask ranges are about "
            f"±{y['half']:.0e} in band depth, so a brain-terrain excess of 0.001-0.002 in band depth "
            "would have shown at most places. No phyllosilicate, Al-OH, sulfate or mafic parameter separates brain "
            "terrain from its surroundings either; the rejected images, whose flagged tiles are the classifier's "
            "mistakes, look the same. At 18-36 m CRISM sees the brain terrain's surface as the same dusty, "
            "spectrally bland mantle as the ground beside it. Near-infrared reflectance samples about the top "
            "millimetre, so this says the surface skin of the ridges is the same material as the ground around them "
            "(most likely the same dust and lag); it cannot test buried ice or ice-cemented material beneath it.",
        ]
    regional = ROOT / "data/results/regional_water_summary.json"
    if regional.exists():
        north = json.loads(regional.read_text())["hemispheres"]["north"]
        out += [
            "",
            "## Water and ice proxies of the region around each image",
            "",
            "`scripts/regional_water.py` samples published maps at each image and compares the confirmed images "
            "between 30° and 50°N with the rejected images, with every searched image where the network found "
            "nothing (weighted to the confirmed images' latitudes in 1° bins), and with those of them whose HiRISE "
            "title names a glacial host landform (LVF, LDA, CCF). Differences are confirmed minus control; the "
            "68% interval resamples 5° cells, because neighbouring images share map cells. These maps are 3 km "
            "(SWIM) to several hundred km (neutrons) across: they describe the region, not the brain terrain.",
            "",
            "| Map | confirmed: median (images, cells) | minus rejected | minus searched, no detection | "
            "minus searched glacial hosts, no detection |",
            "| --- | --- | --- | --- | --- |",
        ]
        for col, label in REGIONAL_LABELS:
            e = north.get(col)
            if not isinstance(e, dict) or "confirmed" not in e:
                continue
            c = e["confirmed"]
            cells = [f"{label} | {c['median']:.3g} ({c['n']}, {c['cells']})"]
            for k in ("rejected", "searched_empty", "searched_empty_glacial_host"):
                if k in e:
                    lo, hi = e[k]["diff_68"]
                    cells.append(f"{e[k]['difference']:+.3g} ({lo:+.3g} to {hi:+.3g})")
                else:
                    cells.append("-")
            out.append("| " + " | ".join(cells) + " |")
        w = north["weh_mons"]
        out += [
            "",
            f"Brain terrain regions hold a little more hydrogen than other searched ground at the same latitude "
            f"(neutron water-equivalent hydrogen {w['confirmed']['median']:.1f} against "
            f"{w['searched_empty']['median']:.1f} wt%), and SWIM's neutron and top-metre ice consistency lean the "
            "same way. Against searched images of the same glacial host landforms the differences shrink to within "
            "their intervals: the extra hydrogen belongs to the debris-covered glaciers that carry brain terrain, "
            "not to the brain terrain. GRS H2O (5° cells) shows nothing. The TES dust cover index (about 4 km) is "
            "slightly lower, meaning dustier, at brain terrain, against glacial hosts without it too; it is the only "
            "map here at a scale near the images where a difference holds against the host landform. "
            "SWIM's geomorphology map counts periglacial landforms, "
            "which include brain terrain, so its difference (and part of the combined index's) is circular.",
        ]
    seasons = ROOT / "data/results/season_signature.json"
    if seasons.exists():
        sig = json.loads(seasons.read_text())
        north = sig["hemispheres"]["north"]
        y = north["yes"]
        names = [n for n in y["templates"] if n in ("fine", "ice_0.02", "ice_0.05", "ice_0.075", "ice_0.1", "ice_0.3")]
        head = " | ".join("finer surface" if n == "fine" else f"ice {float(n[4:]) * 100:g} cm" for n in names)
        out += [
            "",
            "## Night temperatures through the year",
            "",
            "`scripts/themis_seasons.py` finds every THEMIS projected brightness temperature image (band 9, 100 m) "
            "over each site with the sun at least 5° below the horizon (PDS Geosciences ODE search; files from "
            "ASU's PDS archive), and averages the temperature over brain-terrain tiles and the rest of the HiRISE "
            "image, as above. `scripts/season_signature.py` runs the thermal model for the surroundings (uniform "
            f"ground, TI {sig['base_ti']:.0f}) and for brain terrain either {sig['fine_fraction'] * 100:.1f}% less "
            "thermally inert (the inertia map's contrast) or the same surface over ice-cemented ground at a set "
            "depth, at each image's latitude, Ls and local time. Group medians, northern sites, confirmed "
            f"images ({y['n_images']} images at {y['n_sites']} sites, at least 20 THEMIS pixels on brain terrain), "
            "brain terrain minus the rest of the image in K:",
            "",
            f"| Night | Ls | images | measured (68%) | {head} |",
            "| --- | --- | --- | --- | " + " | ".join("---" for _ in names) + " |",
        ]
        for g in y["groups"]:
            lo, hi = g["interval_68"]
            t = " | ".join(f"{g['templates'][n]:+.2f}" for n in names)
            out.append(f"| {'before dawn' if g['time'] == 'dawn' else 'after dusk'} | {g['ls'][0]}-{g['ls'][1]} | "
                       f"{g['n']} | {g['median']:+.2f} ({lo:+.2f} to {hi:+.2f}) | {t} |")
        chi = y["group_chi2"]
        no = north.get("no", {})
        out += [
            "",
            "Each template is allowed one scale factor (the size of the contrast is not known; its pattern through "
            "the night and the year is what is tested): "
            + "; ".join(f"{'finer surface' if n == 'fine' else 'ice ' + format(float(n[4:]) * 100, 'g') + ' cm'} "
                        f"χ² {chi[n]['chi2']:.0f}" for n in names)
            + f", for {chi['fine']['dof']} degrees of freedom.",
            "",
            "Brain terrain is colder than the rest of its image at night in every group "
            f"({y['median_difference']:+.2f} K overall). A slightly less thermally inert surface fits all of them "
            "with one factor "
            f"({chi['fine']['scale']:.2f} of the inertia map's contrast). Ice 5-10 cm down under brain terrain alone "
            "does not: it would make brain terrain warmer than its surroundings in the evenings of northern autumn "
            f"(+0.4 to +0.7 K), where {next(g['n'] for g in y['groups'] if g['time'] == 'dusk' and g['ls'][0] == 180)} "
            "images show it colder. Ice within 2 cm would change the temperature by several kelvin and is ruled out. "
            "Ice 15 cm or more down changes the night by less than the scatter, so a finer surface over a deeper ice "
            "table is not excluded; the model's equilibrium ice table at these latitudes today is metres down. "
            "Rejected images show the same pattern at about half the size "
            f"({no.get('median_difference', float('nan')):+.2f} K), "
            "as the inertia map does.",
        ]
        rows = [r for r in read(ROOT / "data/results/themis_seasons.csv")
                if int(r["px_brain"]) >= sig["min_px"] and r.get("random") not in (None, "", "nan")]
        if rows:
            share = {}
            for v in ("yes", "no"):
                x = [r for r in rows if r["vetting"] == v]
                d, rnd, lo = num(x, "difference"), num(x, "random"), num(x, "random_lo")
                share[v] = (len(x), float(np.median(rnd)), float((d < lo).mean() * 100))
            ny, rno = north["yes"]["group_chi2"], north.get("no", {}).get("group_chi2", {})
            out += [
                "",
                f"The same mask moved within each image reads {share['yes'][1]:+.2f} K (confirmed) and "
                f"{share['no'][1]:+.2f} K (rejected): the cold belongs to the tiles the classifier picks, not to "
                "the mask's size or shape. In a single image, brain terrain is colder than 97.5% of the moved masks in "
                f"{share['yes'][2]:.0f}% of confirmed images and {share['no'][2]:.0f}% of rejected ones. Rejected "
                "sites are colder too, so part of the signal belongs to the textured, low-inertia ground the "
                "classifier responds to, brain terrain or not; matched in latitude, confirmed and rejected sites "
                "do not differ in their median night contrast. Fitted alone, the rejected images (3 groups) give "
                f"χ² {rno.get('fine', {}).get('chi2', float('nan')):.1f} for a finer surface and "
                f"{min(c['chi2'] for n, c in rno.items() if n != 'fine'):.1f} to "
                f"{max(c['chi2'] for n, c in rno.items() if n != 'fine'):.1f} for ice, for 2 degrees of freedom: "
                f"too few images to tell the templates apart (confirmed: {ny['fine']['chi2']:.0f} against "
                f"{min(c['chi2'] for n, c in ny.items() if n != 'fine'):.0f} or more).",
            ]
    out += audit_lines(ROOT, labels, min_px=20)
    out += [
        "",
        "## Not validated",
        "",
        "* Thermal inertia here is the apparent value of one homogeneous layer. A thin dust cover over ice-cemented "
        "ground or a rocky surface (Putzig & Mellon 2007) would give a different subsurface than the model's "
        "single layer.",
        "* The model's night temperatures are about 10 K warmer than THEMIS's with the mosaic's inertia (audit "
        "above). The cause (the model's atmosphere, layering or emissivity against KRC's) has not been found, so "
        "neither the mosaic inertia nor the night-fit inertia is known to be right for this model, and the ice "
        "and freeze-thaw shares depend on which is used.",
        "* The day and night templates come from one surroundings inertia and albedo (the confirmed sites' "
        "medians) and this model, which is warm at night; the emissivity bound scales with the night templates. "
        "Emissivity was tested in THEMIS band 9 only; other bands and TES spectra were not fitted.",
        "* The far ring is 2-6 km from the image whatever lies there (other brain terrain, crater rims, slopes); "
        "it is not a matched control. Neighbouring HiRISE images are targeted (craters, gullies, flows), so they "
        "are not a random sample of the ground 5-30 km away either.",
        "* The property comparison above uses the image centre; the inside-versus-rest section uses the classifier's "
        "tiles, which include its errors (78% of stronger candidates were real on vetting).",
        "* CRISM: only targeted observations already processed as MTRDRs are used (11 confirmed images); the "
        "other targeted (TRDR) observations and the 200 m multispectral map tiles (MRDR) are not read. "
        "BD1900_2 recomputed from the I/F cube follows the team's SU value across 128 m blocks with slope "
        "0.80-1.01, correlation 0.72-0.86 and an offset of +0.004 to +0.0055 (SU higher) in three scenes "
        "(FRT00016C8D, FRT000177A5, HRL0000B29B; `terrain_crism.py check`). The cause is the formula: the "
        "archive's BD1900_2 band is the 1930 nm term alone, which our 1930 nm band depth equals to 9e-6 on all "
        "14 scenes (Mars-Brain-Coral-Network, `brainterrain.crism.bd1930`, pull 7); the script here still "
        "computes the published two-term formula, whose 1985 nm term lowers it. Both are reported and agree on "
        "the inside-minus-rest sign. Scenes from northern autumn and winter "
        "(Ls 214-337) may carry thin frost; the ice parameters are listed but no frost mask is applied. "
        "The near-infrared samples the top millimetres only.",
        "* The seasonal test uses brightness temperature (band 9) as surface temperature, today's orbit and "
        "atmosphere, one albedo, and ice of TI 2000; most images are after dusk or before dawn in northern "
        "spring and summer, and Ls 270-360 has few. Combinations (a finer surface over ice) were not fitted.",
        "* The ice calibration assumes ice-cemented ground of TI 2000 under one dry layer, at one latitude and today's "
        "orbit; slopes, rocks and dust are not modelled. THEMIS mosaic inertias come from images at different seasons "
        "and local times; the calibration uses 4 AM over the whole year.",
        "",
        "## References",
        "",
        "* Christensen, P. R., et al. (2001), Mars Global Surveyor Thermal Emission Spectrometer experiment, "
        "J. Geophys. Res., 106, 23823-23871.",
        "* Putzig, N. E., & Mellon, M. T. (2007), Apparent thermal inertia and the surface heterogeneity of Mars, "
        "Icarus, 191, 68-94.",
        "* Fergason, R. L., Christensen, P. R., & Kieffer, H. H. (2006), High-resolution thermal inertia derived "
        "from THEMIS, J. Geophys. Res., 111, E12004.",
        "* Mellon, M. T., & Jakosky, B. M. (1993), Geographic variations in the thermal and diffusive stability of "
        "ground ice on Mars, J. Geophys. Res., 98, 3345-3364.",
        "* Wilson, J. T., et al. (2018), Equatorial locations of water on Mars: improved resolution maps based on "
        "Mars Odyssey Neutron Spectrometer data, Icarus, 299, 148-160.",
        "* Boynton, W. V., et al. (2007), Concentration of H, Si, Cl, K, Fe, and Th in the low- and mid-latitude "
        "regions of Mars, J. Geophys. Res., 112, E12S99.",
        "* Morgan, G. A., et al. (2021), Availability of subsurface water-ice resources in the northern mid-latitudes "
        "of Mars, Nature Astronomy, 5, 230-236 (SWIM; maps at swim.psi.edu, version 2.0 via JMARS).",
        "* Ruff, S. W., & Christensen, P. R. (2002), Bright and dark regions on Mars: particle size and mineralogical "
        "characteristics based on Thermal Emission Spectrometer data, J. Geophys. Res., 107, 5127.",
        "* Bandfield, J. L. (2007), High-resolution subsurface water-ice distributions on Mars, Nature, 447, 64-67.",
        "* Viviano-Beck, C. E., et al. (2014), Revised CRISM spectral parameters and summary products based on the "
        "currently detected mineral diversity on Mars, J. Geophys. Res. Planets, 119, 1403-1431.",
        "* Seelos, F. P., et al., CRISM TER and MTRDR products: MRO CRISM Map-projected Targeted Reduced Data Record "
        "archive (PDS Geosciences Node, MROCR_4001, document seelos_2014.pdf and crism_dpsis.pdf).",
        "* THEMIS quantitative thermal inertia 100 m global mosaic, Arizona State University (JMARS layer "
        "`thm_ti_100m_32bit`).",
        "",
    ]
    (ROOT / "docs" / "SITES.md").write_text("\n".join(out))
    print("\n".join(out))


if __name__ == "__main__":
    main()
