"""Tests for scripts/terrain_crism.py: CRISM MTRDR geometry, band reads, band depths, tile statistics (no network)."""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
_spec = importlib.util.spec_from_file_location("terrain_crism", SCRIPTS / "terrain_crism.py")
tc = importlib.util.module_from_spec(_spec)
sys.modules["terrain_crism"] = tc
_spec.loader.exec_module(tc)

# Map projection block of FRT00016C8D_07_SR167J_MTR3.LBL (PDS, CRISM MTRDR), verbatim.
MTRDR_LABEL = """
OBJECT                         = IMAGE_MAP_PROJECTION
  MAP_PROJECTION_TYPE          = "EQUIRECTANGULAR"
  CENTER_LATITUDE              =  40.0000000 <DEGREE>
  CENTER_LONGITUDE             =   0.0000000 <DEGREE>
  MAP_RESOLUTION               = 3284.9885735
  MAP_SCALE                    =   0.0180000
  MINIMUM_LATITUDE             =  39.9663030 <DEGREE>
  MAXIMUM_LATITUDE             =  40.2265780 <DEGREE>
  WESTERNMOST_LONGITUDE        = -177.8067900 <DEGREE>
  EASTERNMOST_LONGITUDE        = -177.4618600 <DEGREE>
  LINE_PROJECTION_OFFSET       = 132144.8500000 <PIXEL>
  SAMPLE_PROJECTION_OFFSET     = 447442.4111111 <PIXEL>
END_OBJECT                     = IMAGE_MAP_PROJECTION
OBJECT                     = IMAGE
  LINES                    = 856
  LINE_SAMPLES             = 869
  SAMPLE_TYPE              = PC_REAL
  SAMPLE_BITS              = 32
  BANDS                    = 3
  BAND_STORAGE_TYPE        = BAND_SEQUENTIAL
  BAND_NAME                = ( "R770",
                               "BD1900_2",
                               "D2300" )
END_OBJECT                 = IMAGE
"""


def test_label_reads_projection_and_band_names() -> None:
    lab = tc.parse_mtrdr_label(MTRDR_LABEL)
    assert lab["LINES"] == 856 and lab["LINE_SAMPLES"] == 869
    assert lab["bands"] == ["R770", "BD1900_2", "D2300"]


def test_pixel_grid_spans_the_label_extent() -> None:
    """The first and last pixel edges land on the label's own latitude and longitude limits (independent numbers)."""
    lab = tc.parse_mtrdr_label(MTRDR_LABEL)
    lat_top, lon_left = tc.mtrdr_latlon(lab, np.array([0.0]), np.array([0.0]))
    lat_bot, lon_right = tc.mtrdr_latlon(lab, np.array([lab["LINES"]]), np.array([lab["LINE_SAMPLES"]]))
    assert lat_top[0] == pytest.approx(40.2265780, abs=2 / 3284.99)
    assert lat_bot[0] == pytest.approx(39.9663030, abs=2 / 3284.99)
    assert lon_left[0] == pytest.approx(360 - 177.8067900, abs=0.002)
    assert lon_right[0] == pytest.approx(360 - 177.4618600, abs=0.002)


def test_band_offsets_read_the_right_plane(tmp_path: Path) -> None:
    lines, samples, bands = 4, 5, 3
    cube = np.arange(lines * samples * bands, dtype="<f4").reshape(bands, lines, samples)
    f = tmp_path / "cube.img"
    f.write_bytes(cube.tobytes())
    for b in range(bands):
        got = tc.read_band(f.read_bytes, b, lines, samples)
        np.testing.assert_array_equal(got, cube[b])


def test_null_values_become_nan() -> None:
    a = np.array([[0.01, 65535.0], [-0.02, np.nan]], dtype="<f4")
    out = tc.clean(a)
    assert np.isnan(out[0, 1]) and np.isnan(out[1, 1])
    assert out[0, 0] == pytest.approx(0.01)


def test_bd1900_of_a_flat_spectrum_is_zero_and_of_a_known_band_matches_the_formula() -> None:
    """Viviano-Beck et al. (2014) BD1900_2 on synthetic spectra: zero on a straight continuum, and the
    analytic value for a box absorption that removes a known fraction at 1930 and 1985 nm."""
    wl = np.arange(1800.0, 2120.0, 6.55)
    cont = 0.2 + 0.0001 * (wl - 1800.0)
    assert tc.bd1900_2(wl, cont[:, None])[0] == pytest.approx(0.0, abs=1e-9)
    spec = cont.copy()
    spec[(wl > 1900) & (wl < 2010)] *= 0.9  # 10 % deep at both 1930 and 1985 nm
    assert tc.bd1900_2(wl, spec[:, None])[0] == pytest.approx(0.10, abs=1e-6)


def test_tile_means_place_crism_pixels_in_hirise_tiles() -> None:
    """Points at known tile centres land in their tile; tiles without points are NaN."""
    lab = {
        "MAP_RESOLUTION": 236865.0,
        "CENTER_LATITUDE": 40.0,
        "CENTER_LONGITUDE": 180.0,
        "LINE_PROJECTION_OFFSET": 40.1 * 236865.0,
        "SAMPLE_PROJECTION_OFFSET": 0.0,
    }
    shape = (3, 2)
    i, j = np.mgrid[0:3, 0:2]
    lat, lon = tc.tile_latlon(lab, (i + 0.5) * tc.TILE_PX, (j + 0.5) * tc.TILE_PX)
    vals = (10 * i + j).astype(float)
    m, n = tc.tile_means_latlon(lab, shape, lat.ravel(), lon.ravel(), vals.ravel())
    np.testing.assert_allclose(m, vals)
    np.testing.assert_array_equal(n, np.ones(shape))
    m2, n2 = tc.tile_means_latlon(lab, shape, lat.ravel()[:2], lon.ravel()[:2], vals.ravel()[:2])
    assert np.isnan(m2[2, 0]) and n2[2, 0] == 0


def test_planted_hydration_is_found_and_texture_alone_is_not() -> None:
    rng = np.random.default_rng(1)
    shape = (40, 12)
    brain = np.zeros(shape, bool)
    brain[10:25, 3:9] = True
    valid = np.ones(shape, bool)
    base = rng.normal(0.005, 0.001, shape)
    planted = base + 0.004 * brain
    r = tc.inside_around(planted, brain, valid)
    assert r["inside"] - r["around"] == pytest.approx(0.004, abs=0.001)
    lo, mid, hi = tc.moved_mask(planted, brain, valid, n=200)
    assert r["inside"] > hi
    r0 = tc.inside_around(base, brain, valid)
    lo0, _, hi0 = tc.moved_mask(base, brain, valid, n=200)
    assert lo0 <= r0["inside"] <= hi0


def test_albedo_residual_removes_a_band_that_only_follows_brightness() -> None:
    """A band depth that is a linear function of R770 leaves no residual difference, a planted one stays."""
    rng = np.random.default_rng(2)
    shape = (30, 10)
    brain = np.zeros(shape, bool)
    brain[5:15, 2:7] = True
    r770 = rng.normal(0.25, 0.02, shape) + 0.03 * brain
    bd = 0.002 + 0.05 * (r770 - 0.25)
    valid = np.ones(shape, bool)
    res = tc.albedo_residual(bd, r770, valid)
    r = tc.inside_around(res, brain, valid)
    assert abs(r["inside"] - r["around"]) < 1e-9
    res2 = tc.albedo_residual(bd + 0.003 * brain, r770, valid)
    r2 = tc.inside_around(res2, brain, valid)
    assert r2["inside"] - r2["around"] > 0.001


def test_sites_are_validated(tmp_path: Path) -> None:
    f = tmp_path / "s.csv"
    f.write_text("image_id,lat,lon,vetting,pt,product,share_of_hirise,label_url\nX,95,10,yes,MTRDR,p,0.5,u\n")
    with pytest.raises(SystemExit, match="latitude"):
        tc.read_coverage(f)


def test_expected_pixels_per_tile() -> None:
    """An 18 m MTRDR pixel (MAP_RESOLUTION 3284.99 px/deg on the label's sphere) in a 128 m tile."""
    n = tc.expected_pixels({"MAP_SCALE": 0.25}, {"MAP_RESOLUTION": 3284.9885735})
    assert n == pytest.approx((128.0 / 18.0) ** 2, rel=1e-3)
