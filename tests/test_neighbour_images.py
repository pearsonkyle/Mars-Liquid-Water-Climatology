"""Tests for scripts/neighbour_images.py: neighbouring HiRISE images with no brain terrain as a control."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
for mod in ("terrain_thermal", "neighbour_images"):
    spec = importlib.util.spec_from_file_location(mod, ROOT / "scripts" / f"{mod}.py")
    m = importlib.util.module_from_spec(spec)
    sys.modules[mod] = m
    spec.loader.exec_module(m)
ni = sys.modules["neighbour_images"]
tt = sys.modules["terrain_thermal"]
sys.path.insert(0, str(ROOT / "tests"))
from test_terrain_thermal import LABEL  # noqa: E402


def test_distance_against_haversine() -> None:
    """Great-circle distance on a 3389.5 km sphere (independent haversine formula)."""
    lat1, lon1, lat2, lon2 = 40.0, 10.0, 40.2, 359.9
    p1, p2, dl = np.radians(lat1), np.radians(lat2), np.radians(lon2 - lon1)
    h = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    ref = 2 * 3389.5 * np.arcsin(np.sqrt(h))
    assert ni.distance_km(lat1, lon1, np.array([lat2]), np.array([lon2]))[0] == pytest.approx(ref, rel=1e-9)


def test_neighbours_keep_the_distance_band_and_drop_flagged() -> None:
    empty = {"ESP_1_RED": {"lat": 40.0, "lon": 10.1}, "ESP_2_RED": {"lat": 40.0, "lon": 10.5},
             "ESP_3_RED": {"lat": 42.0, "lon": 10.0}, "ESP_4_RED": {"lat": 40.1, "lon": 10.0}}
    got = ni.neighbours(40.0, 10.0, empty, (5.0, 30.0), exclude={"ESP_4"})
    assert [g["name"] for g in got] == ["ESP_2"]
    assert got[0]["distance_km"] == pytest.approx(ni.distance_km(40, 10, np.array([40.0]), np.array([10.5]))[0])


def test_footprint_median_reads_only_the_image() -> None:
    """A grid 100 inside the HiRISE rectangle and 300 outside gives 100."""
    lab = tt.parse_label(LABEL)
    north = lab["MAXIMUM_LATITUDE"] + 0.05
    south = lab["MINIMUM_LATITUDE"] - 0.05
    west = lab["WESTERNMOST_LONGITUDE"] - 0.05
    east = lab["EASTERNMOST_LONGITUDE"] + 0.05
    w, h = int(round((east - west) * tt.THEMIS_PPD)), int(round((north - south) * tt.THEMIS_PPD))
    ppd = w / (east - west)
    r, c = np.mgrid[0:h, 0:w]
    line, sample = tt.latlon_pixel(lab, north - (r + 0.5) / ppd, west + (c + 0.5) / ppd)
    inside = (line >= 0) & (line < lab["LINES"]) & (sample >= 0) & (sample < lab["LINE_SAMPLES"])
    grid = np.where(inside, 100.0, 300.0)
    grid[0, 0] = np.nan
    med, n = ni.footprint_median(lab, grid, north, west, ppd)
    assert med == 100.0 and n == int(inside.sum())


def test_summary_against_direct_medians() -> None:
    sites = [{"name": f"S{i}", "vetting": "yes", "ti_brain": str(190 + i), "ti_other": str(200 + i)} for i in range(6)]
    rows = [{"site": f"S{i}", "ti_neighbour": 210.0 + i + j} for i in range(6) for j in (0, 2)]
    rows.append({"site": "S0", "ti_neighbour": float("nan")})
    g = ni.summary(rows, sites)["yes"]
    assert g["sites"] == 6 and g["neighbours"] == 12
    assert g["brain_minus_neighbours"]["median"] == pytest.approx(-21.0)
    assert g["other_minus_neighbours"]["median"] == pytest.approx(-11.0)
    assert g["brain_minus_neighbours"]["lower_share"] == 1.0
