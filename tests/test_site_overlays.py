"""Tests for scripts/site_overlays.py: where the mask, the footprint and the far ring fall on the THEMIS grid."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for mod in ("terrain_thermal", "site_overlays"):
    spec = importlib.util.spec_from_file_location(mod, ROOT / "scripts" / f"{mod}.py")
    m = importlib.util.module_from_spec(spec)
    sys.modules[mod] = m
    spec.loader.exec_module(m)
so = sys.modules["site_overlays"]
tt = sys.modules["terrain_thermal"]
sys.path.insert(0, str(ROOT / "tests"))
from test_terrain_thermal import LABEL  # noqa: E402


def _grid(lab: dict) -> tuple[float, float, float, tuple[int, int]]:
    north = lab["MAXIMUM_LATITUDE"] + tt.MARGIN_DEG
    south = lab["MINIMUM_LATITUDE"] - tt.MARGIN_DEG
    west = lab["WESTERNMOST_LONGITUDE"] - tt.MARGIN_DEG
    east = lab["EASTERNMOST_LONGITUDE"] + tt.MARGIN_DEG
    w, h = int(round((east - west) * tt.THEMIS_PPD)), int(round((north - south) * tt.THEMIS_PPD))
    return north, west, w / (east - west), (h, w)


def test_footprint_area_matches_the_image() -> None:
    """The HiRISE footprint covers LINES x LINE_SAMPLES x MAP_SCALE^2 of ground: count of 100 m grid pixels."""
    lab = tt.parse_label(LABEL)
    north, west, ppd, shape = _grid(lab)
    brain = np.zeros(tt.mask_shape(lab), bool)
    m = so.grid_masks(lab, brain, shape, north, west, ppd)
    area_km2 = lab["LINES"] * lab["LINE_SAMPLES"] * lab["MAP_SCALE"] ** 2 / 1e6
    px_km2 = (1 / ppd * 59.27) * (1 / ppd * 59.27 * np.cos(np.radians(-43.08)))
    assert abs(m["footprint"].sum() * px_km2 / area_km2 - 1) < 0.05
    assert not m["brain"].any()
    assert not (m["ring"] & m["footprint"]).any()


def test_brain_tiles_land_in_their_quarter() -> None:
    """Brain terrain only in the mask's top-left quarter falls in the footprint's north-west quarter."""
    lab = tt.parse_label(LABEL)
    north, west, ppd, shape = _grid(lab)
    brain = np.zeros(tt.mask_shape(lab), bool)
    brain[: brain.shape[0] // 2, : brain.shape[1] // 2] = True
    m = so.grid_masks(lab, brain, shape, north, west, ppd)
    r, c = np.nonzero(m["brain"])
    fr, fc = np.nonzero(m["footprint"])
    assert r.max() <= np.median(fr) + 2 and c.max() <= np.median(fc) + 2
    assert 0.15 < m["brain"].sum() / m["footprint"].sum() < 0.3


def test_relative_colours_are_centred_on_the_surroundings() -> None:
    rgb = so.relative_rgb(np.array([[100.0, 75.0, 125.0, np.nan]]), 100.0, 0.25)
    assert rgb.shape == (1, 4, 4)
    assert rgb[0, 3, 3] == 0
    assert rgb[0, 1, 2] > rgb[0, 1, 0] and rgb[0, 2, 0] > rgb[0, 2, 2]
