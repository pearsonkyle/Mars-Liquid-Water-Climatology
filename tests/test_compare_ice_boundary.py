"""Tests for scripts/compare_ice_boundary.py.

Reference: Chamberlain & Boynton (2007, JGR 112, E06009), Table 2 - the equatorward limit of stable ground ice
for obliquities 10-45 deg (zero eccentricity). The published rows are transcribed, not digitized from a figure,
so they are checked against the paper's stated trends: the limit moves equatorward as tilt rises, in both
hemispheres, and the atmospheric water column peaks at 35 deg.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "compare_ice_boundary", Path(__file__).resolve().parents[1] / "scripts" / "compare_ice_boundary.py"
)
cib = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cib)


def test_boundary_is_the_equatorward_edge_of_the_polar_ice() -> None:
    lat = np.arange(-89.0, 90.0, 1.0)
    z = np.where(np.abs(lat) >= 50, 0.1, np.nan)
    z[lat == 10] = 0.5  # an isolated low-latitude patch does not move the polar margin
    north, south = cib.stability_boundary(lat, z)
    assert north == 50.0
    assert south == -50.0


def test_no_ice_gives_none() -> None:
    lat = np.arange(-89.0, 90.0, 1.0)
    assert cib.stability_boundary(lat, np.full(lat.size, np.nan)) == (None, None)


def test_global_ice_reaches_the_equator() -> None:
    lat = np.arange(-89.0, 90.0, 1.0)
    north, south = cib.stability_boundary(lat, np.full(lat.size, 0.2))
    assert north == 0.0 and south == 0.0


def test_transcribed_table_follows_the_papers_trends() -> None:
    rows = cib.CHAMBERLAIN_BOYNTON_2007
    obl = [r["obliquity"] for r in rows]
    assert obl == sorted(obl)
    north = [r["north_limit"] for r in rows]
    south = [r["south_limit"] for r in rows]
    assert all(a > b for a, b in zip(north, north[1:], strict=False))
    assert all(a < b for a, b in zip(south, south[1:], strict=False))
    water = {r["obliquity"]: r["water_pr_um"] for r in rows}
    assert max(water, key=water.get) == 35
    assert water[25] == pytest.approx(20.5)


def test_rejects_bad_grid(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="freeze_thaw_grid"):
        cib.compare(tmp_path / "missing.npz")


def test_sensitivity_grid_is_reported_beside_the_main_one(tmp_path: Path) -> None:
    lat = np.arange(-89.0, 90.0, 1.0)
    obl = np.array([25.19, 45.0])
    narrow = np.where(np.abs(lat) >= 50, 0.1, np.nan)
    z_main = np.stack([np.stack([narrow, narrow])] * 2)
    z_wet = np.stack([np.stack([narrow, np.full(lat.size, 0.1)])] * 2)
    for name, z, hum in (("main.npz", z_main, "cb2007"), ("wet.npz", z_wet, "wet")):
        np.savez(tmp_path / name, lat=lat, obliquity=obl, ls_perihelion=np.array([251.0, 71.0]), z_ice=z,
                 humidity=np.array(hum))
    out = cib.compare(tmp_path / "main.npz", tmp_path / "wet.npz")
    assert out["humidity"] == "cb2007"
    row45 = next(r for r in out["rows"] if r["obliquity"] == 45.0)
    assert row45["model"]["ls251"]["north_limit"] == 50.0
    sens = row45["sensitivity"]
    assert (sens["humidity"], sens["north_limit"], sens["south_limit"], sens["water_pr_um"]) == ("wet", 0.0, 0.0, 600.0)
    assert sens["north_band"]["icy"] == sens["north_band"]["of"]


def test_band_ice_counts_icy_latitudes_and_depth_range() -> None:
    lat = np.arange(30.0, 46.0, 1.0)
    z = np.where(lat >= 40, 0.1 + 0.01 * (lat - 40), np.nan)
    out = cib.band_ice(lat, z, (33.7, 45.4))
    assert out == {"icy": 6, "of": 12, "z_min": pytest.approx(0.1), "z_max": pytest.approx(0.15)}
    assert cib.band_ice(lat, np.full(lat.size, np.nan), (33.7, 45.4))["z_min"] is None
