"""Where ground ice is stable, by obliquity: this model against published models.

The equatorward limit of stable ground ice moves with obliquity. This script reads that limit from the model
grid (``data/results/freeze_thaw_grid.npz``) and sets it beside:

* Chamberlain & Boynton (2007, JGR 112, E06009; doi 10.1029/2006JE002801), Table 2, rows ob10-ob45: limit
  latitude in each hemisphere and the atmospheric water column used, for zero eccentricity. Transcribed from
  the published table (not digitized from a figure).
* Aharonson et al. (2026, Icarus 444, 116772; doi 10.1016/j.icarus.2025.116772), GCM-coupled ice table, as
  stated in the text: limit near 58 deg in both hemispheres today and near 70 deg at 15 deg obliquity. Their
  Fig. 3 zonal means were not digitized.

The water column assumed for each obliquity is the main control on the limit, so it is reported too. The
grid built with the earlier, wetter table (``freeze_thaw_grid_wet.npz``) is reported as a sensitivity case.

Usage: python scripts/compare_ice_boundary.py
Writes data/results/ice_boundary_literature.json (read by scripts/validate_model.py).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marsclimate.ice import water_column_for_obliquity  # noqa: E402

CHAMBERLAIN_BOYNTON_2007: list[dict[str, float]] = [
    {"obliquity": 10, "water_pr_um": 0.0087, "south_limit": -73.2, "north_limit": 73.7},
    {"obliquity": 15, "water_pr_um": 0.33, "south_limit": -64.8, "north_limit": 64.0},
    {"obliquity": 20, "water_pr_um": 4.0, "south_limit": -57.1, "north_limit": 53.9},
    {"obliquity": 25, "water_pr_um": 20.5, "south_limit": -47.0, "north_limit": 40.7},
    {"obliquity": 30, "water_pr_um": 100.0, "south_limit": -35.3, "north_limit": 23.7},
    {"obliquity": 35, "water_pr_um": 128.0, "south_limit": -30.2, "north_limit": 19.3},
    {"obliquity": 40, "water_pr_um": 110.0, "south_limit": -27.2, "north_limit": 16.9},
    {"obliquity": 45, "water_pr_um": 94.0, "south_limit": -22.6, "north_limit": 13.8},
]
CHAMBERLAIN_BOYNTON_PRESENT = {"water_pr_um": 14.1, "south_limit": -46.3, "north_limit": 47.0}
AHARONSON_2026 = [
    {"obliquity": 25.19, "limit_abs_lat": 58.0, "note": "about 58 deg in both hemispheres (text)"},
    {"obliquity": 15.0, "limit_abs_lat": 70.0, "note": "boundary reaches 70 deg (text)"},
]


def stability_boundary(lat: NDArray[np.float64], z_ice: NDArray[np.float64]) -> tuple[float | None, float | None]:
    """Equatorward edge of the ice that is continuous from each pole: (north limit, south limit).

    Isolated patches equatorward of a gap are ignored. ``None`` where a hemisphere has no ice next to its pole.
    """
    lat = np.asarray(lat, dtype=float)
    icy = np.isfinite(np.asarray(z_ice, dtype=float))
    limits: list[float | None] = []
    for hemi in (lat >= 0, lat <= 0):
        order = np.argsort(-np.abs(lat[hemi]))  # pole first
        lats, ok = lat[hemi][order], icy[hemi][order]
        if not ok.size or not ok[0]:
            limits.append(None)
            continue
        gap = np.flatnonzero(~ok)
        last = (gap[0] - 1) if gap.size else ok.size - 1
        limits.append(float(lats[last]))
    return limits[0], limits[1]


def _limits(grid_path: Path) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64],
                                     NDArray[np.float64], str]:
    if not grid_path.exists():
        raise FileNotFoundError(f"{grid_path} not found: run scripts/run_freeze_thaw.py to make freeze_thaw_grid.npz")
    with np.load(grid_path) as g:
        humidity = str(g["humidity"]) if "humidity" in g.files else "wet"
        return g["lat"], g["obliquity"], g["ls_perihelion"], g["z_ice"], humidity


BANDS = {"north": (33.7, 45.4), "south": (-49.1, -29.8)}  # brain terrain latitude bands


def band_ice(lat: NDArray[np.float64], z_ice: NDArray[np.float64], band: tuple[float, float]) -> dict:
    """How many latitudes in ``band`` hold stable ice, and the range of ice-table depths there (m)."""
    m = (lat >= band[0]) & (lat <= band[1])
    z = z_ice[m]
    ok = np.isfinite(z)
    return {"icy": int(ok.sum()), "of": int(m.sum()),
            "z_min": float(z[ok].min()) if ok.any() else None, "z_max": float(z[ok].max()) if ok.any() else None}


def compare(grid_path: Path, sensitivity_path: Path | None = None) -> dict:
    """Model limits per obliquity and perihelion, beside the published values.

    ``sensitivity_path`` is a second grid (another humidity table) reported beside the first.
    """
    lat, obl, lsp, z_ice, humidity = _limits(grid_path)
    other = _limits(sensitivity_path) if sensitivity_path is not None else None
    rows = []
    for ref in CHAMBERLAIN_BOYNTON_2007:
        j = int(np.argmin(np.abs(obl - ref["obliquity"])))
        if abs(obl[j] - ref["obliquity"]) > 0.5:
            continue
        model = {}
        for p, ls in enumerate(lsp):
            n, s = stability_boundary(lat, z_ice[p, j])
            model[f"ls{ls:.0f}"] = {"north_limit": n, "south_limit": s,
                                    **{f"{b}_band": band_ice(lat, z_ice[p, j], r) for b, r in BANDS.items()}}
        row = {
            "obliquity": float(obl[j]),
            "model_water_pr_um": round(water_column_for_obliquity(float(obl[j]), humidity), 2),
            "model": model,
            "cb2007": ref,
        }
        if other is not None:
            olat, oobl, olsp, oz, ohum = other
            k = int(np.argmin(np.abs(oobl - obl[j])))
            n, s = stability_boundary(olat, oz[0, k])
            row["sensitivity"] = {"humidity": ohum, "north_limit": n, "south_limit": s,
                                  "water_pr_um": round(water_column_for_obliquity(float(oobl[k]), ohum), 2),
                                  **{f"{b}_band": band_ice(olat, oz[0, k], r) for b, r in BANDS.items()}}
        rows.append(row)
    return {
        "grid": str(grid_path.relative_to(ROOT)) if grid_path.is_relative_to(ROOT) else str(grid_path),
        "humidity": humidity,
        "rows": rows,
        "cb2007_present": CHAMBERLAIN_BOYNTON_PRESENT,
        "aharonson2026": AHARONSON_2026,
    }


def main() -> None:
    results = ROOT / "data" / "results"
    wet = results / "freeze_thaw_grid_wet.npz"
    out = compare(results / "freeze_thaw_grid.npz", wet if wet.exists() else None)
    path = ROOT / "data" / "results" / "ice_boundary_literature.json"
    path.write_text(json.dumps(out, indent=1) + "\n")
    for r in out["rows"]:
        m = r["model"]
        print(f"{r['obliquity']:5.2f}  model N/S (Ls251) {m['ls251']['north_limit']}/{m['ls251']['south_limit']}"
              f"  (Ls71) {m['ls71']['north_limit']}/{m['ls71']['south_limit']}"
              f"  CB07 {r['cb2007']['north_limit']}/{r['cb2007']['south_limit']}"
              f"  water {r['model_water_pr_um']} vs {r['cb2007']['water_pr_um']} pr-um")
    print(f"wrote {path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
