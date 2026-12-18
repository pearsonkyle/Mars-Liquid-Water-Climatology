"""Tests for scripts/themis_seasons.py (no network)."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "themis_seasons", Path(__file__).resolve().parents[1] / "scripts" / "themis_seasons.py"
)
ts = importlib.util.module_from_spec(_spec)
sys.modules["themis_seasons"] = ts
_spec.loader.exec_module(ts)

# Lines from the PDS label of I55977011PBT.IMG (THEMIS projected brightness temperature, band 9)
LABEL = """PDS_VERSION_ID = PDS3
RECORD_BYTES = 3296
LABEL_RECORDS = 1
^IMAGE = 2
    MAP_PROJECTION_TYPE = "SINUSOIDAL"
    CENTER_LATITUDE = 0.000
    CENTER_LONGITUDE = 19.831
    MINIMUM_LATITUDE = 35.331
    MAXIMUM_LATITUDE = 41.362
    WESTERNMOST_LONGITUDE = 18.942
    EASTERNMOST_LONGITUDE = 20.717
    MAP_RESOLUTION = 592.747
    SAMPLE_PROJECTION_OFFSET = 430.500
    LINE_PROJECTION_OFFSET = 24518.500
    LINES = 3576
    LINE_SAMPLES = 824
    SAMPLE_TYPE = PC_REAL
    SAMPLE_BITS = 32
LOCAL_TIME = 18.309
SOLAR_LONGITUDE = 168.514
END
"""


def test_label_and_projection_reproduce_the_bounding_box() -> None:
    lab = ts.parse_themis_label(LABEL)
    assert lab["LOCAL_TIME"] == pytest.approx(18.309) and lab["SOLAR_LONGITUDE"] == pytest.approx(168.514)
    assert lab["image_offset"] == 3296
    lat, lon = ts.themis_latlon(lab, np.array([0.0, lab["LINES"]]), np.array([lab["LINE_SAMPLES"], 0.0]))
    assert lat[0] == pytest.approx(41.362, abs=0.003)
    assert lat[1] == pytest.approx(35.331, abs=0.003)
    assert lon[0] == pytest.approx(20.717, abs=0.005)  # east edge at the north end
    assert lon[1] == pytest.approx(18.942, abs=0.005)  # west edge at the south end


def test_lines_for_a_latitude_range() -> None:
    lab = ts.parse_themis_label(LABEL)
    l0, l1 = ts.lines_for(lab, 38.0, 38.2)
    lat, _ = ts.themis_latlon(lab, np.array([l0, l1]), np.array([0.0, 0.0]))
    assert lat[0] >= 38.2 - 0.002 and lat[1] <= 38.0 + 0.002
    assert ts.lines_for(lab, 50.0, 51.0) is None


def test_contrast_of_brain_and_other_pixels() -> None:
    tile = np.array([[0, 0, 1, 1, -1], [0, 2, 2, 3, 3]])  # -1: off the HiRISE image
    brain = np.array([True, False, False, True])
    valid = np.array([True, True, True, False])
    bt = np.array([[180.0, 182, 170, 171, 150], [179, 172, np.nan, 160, 160]])
    r = ts.contrast(bt, tile, brain, valid, min_px=2)
    assert r["t_brain"] == pytest.approx(np.mean([180, 182, 179]))  # tile 3 is not valid
    assert r["t_other"] == pytest.approx(np.mean([170, 171, 172]))
    assert ts.contrast(bt, tile, brain, valid, min_px=4) is None


def test_read_sites_needs_vetting(tmp_path: Path) -> None:
    f = tmp_path / "s.csv"
    f.write_text("name,lat,lon\nESP_1,40,10\n")
    with pytest.raises(SystemExit):
        ts.read_sites(f)


def test_shifted_contrast_reads_the_background() -> None:
    brain = np.zeros((6, 6), bool)
    brain[1:3, 1:3] = True
    valid = np.ones(36, bool)
    tile = np.repeat(np.arange(36), 4)  # four pixels a tile
    bt = np.full(tile.size, 200.0)
    bt[np.isin(tile, np.flatnonzero(brain.ravel()))] = 195.0  # brain terrain is 5 K colder
    mid, lo, hi = ts.shifted_contrast(bt, tile, brain, valid, n=300, seed=2)
    assert mid == pytest.approx(0.0) and lo == pytest.approx(0.0) and hi == pytest.approx(0.0)
