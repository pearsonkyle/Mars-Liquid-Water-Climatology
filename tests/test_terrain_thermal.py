"""Tests for scripts/terrain_thermal.py: HiRISE tile positions and inside / outside statistics (no network)."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "terrain_thermal", Path(__file__).resolve().parents[1] / "scripts" / "terrain_thermal.py"
)
tt = importlib.util.module_from_spec(_spec)
sys.modules["terrain_thermal"] = tt
_spec.loader.exec_module(tt)

# Lines from the PDS label of ESP_047346_1365_RED.LBL (HiRISE RDR, equirectangular).
LABEL = """
    MAP_PROJECTION_TYPE          = "EQUIRECTANGULAR"
    A_AXIS_RADIUS                = 3387.887658234 <KM>
    POSITIVE_LONGITUDE_DIRECTION = EAST
    CENTER_LATITUDE              = -40.000 <DEG>
    CENTER_LONGITUDE             = 180.000 <DEG>
    MAP_RESOLUTION               = 236519.17729545 <PIX/DEG>
    MAP_SCALE                    = 0.25 <METERS/PIXEL>
    MAXIMUM_LATITUDE             = -43.011085530335 <DEG>
    MINIMUM_LATITUDE             = -43.145725099976 <DEG>
    LINE_PROJECTION_OFFSET       = -10172945.5 <PIXEL>
    SAMPLE_PROJECTION_OFFSET     = -13298164.5 <PIXEL>
    EASTERNMOST_LONGITUDE        = 253.51963069063 <DEG>
    WESTERNMOST_LONGITUDE        = 253.39583453885 <DEG>
        LINES                      = 31845
        LINE_SAMPLES               = 22431
END
"""


def test_label_projection_reproduces_the_labels_corners() -> None:
    """The label's own bounding box is the independent reference for the projection."""
    lab = tt.parse_label(LABEL)
    lat, lon = tt.pixel_latlon(lab, np.array([0.0, lab["LINES"]]), np.array([0.0, lab["LINE_SAMPLES"]]))
    assert lat[0] == pytest.approx(-43.011085530335, abs=2e-5)
    assert lat[1] == pytest.approx(-43.145725099976, abs=2e-5)
    assert lon[0] == pytest.approx(253.39583453885, abs=2e-5)
    assert lon[1] == pytest.approx(253.51963069063, abs=2e-5)


def test_tile_grid_matches_the_classifier_mask() -> None:
    """mobilenet_128 at rlevel 2: one mask pixel per 512 x 512 full-resolution pixels (62 x 43 for this image)."""
    lab = tt.parse_label(LABEL)
    assert tt.mask_shape(lab) == (62, 43)
    lat, lon = tt.tile_centres(lab, (62, 43))
    assert lat.shape == lon.shape == (62, 43)
    assert lat[0, 0] == pytest.approx(-43.011085530335 - 256 / 236519.17729545, abs=2e-5)
    assert np.all(np.diff(lat[:, 0]) < 0) and np.all(np.diff(lon[0]) > 0)


def test_valid_tiles_from_thumbnail() -> None:
    thumb = np.zeros((40, 20))
    thumb[:, 5:15] = 100  # data in the middle columns only
    ok = tt.valid_tiles(thumb, (4, 4))
    np.testing.assert_array_equal(ok[0], [False, True, True, False])


def test_inside_outside_recovers_a_known_contrast() -> None:
    rng = np.random.default_rng(1)
    ti = rng.normal(200, 5, (30, 20))
    brain = np.zeros((30, 20), bool)
    brain[5:15, 4:12] = True
    ti[brain] += 40
    valid = np.ones_like(brain)
    valid[:, :2] = False
    ti[0, 0] = np.nan
    r = tt.inside_outside(ti, brain, valid)
    assert r["n_in"] == 80 and r["n_out"] == 30 * 18 - 80
    assert r["ti_in"] - r["ti_out"] == pytest.approx(40, abs=4)
    assert tt.inside_outside(ti, np.zeros_like(brain), valid) is None


def test_shifted_control_reads_the_background() -> None:
    ti = np.full((40, 30), 200.0)
    ti[:, 15:] = 260.0  # a gradient across the image that the brain mask does not see
    brain = np.zeros((40, 30), bool)
    brain[5:10, 2:6] = True
    ti[brain] = 150.0
    valid = np.ones_like(brain)
    c, lo, hi = tt.shifted_control(ti, brain, valid, n=400, seed=1)
    assert 200.0 <= lo <= c <= hi <= 260.0  # never the brain tiles' own value
    assert np.isnan(tt.shifted_control(ti, brain, np.zeros_like(valid))[0])


def test_signed_rank_and_bootstrap() -> None:
    d = np.array([12.0, 8, 15, 9, 11, 10, 14, -2, 13, 7])
    p = tt.signed_rank_p(d)
    from scipy import stats

    assert p == pytest.approx(stats.wilcoxon(d).pvalue, rel=1e-9)
    lo, hi = tt.bootstrap_median(d, seed=3)
    assert lo < np.median(d) < hi


def test_read_sites_rejects_bad_rows(tmp_path: Path) -> None:
    f = tmp_path / "s.csv"
    f.write_text("name,lat,lon,vetting\nESP_1,95,10,yes\n")
    with pytest.raises(SystemExit, match="latitude"):
        tt.read_sites(f)
    f.write_text("name,lat,lon,vetting\nESP_1,40,10,perhaps\n")
    with pytest.raises(SystemExit, match="vetting"):
        tt.read_sites(f)


def test_far_ring_reads_only_the_ring() -> None:
    lab = {"LINES": 4000.0, "LINE_SAMPLES": 2000.0, "MAP_SCALE": 0.5, "MAP_RESOLUTION": 118259.6,
           "LINE_PROJECTION_OFFSET": 40.0 * 118259.6, "SAMPLE_PROJECTION_OFFSET": 0.0, "CENTER_LATITUDE": 0.0,
           "CENTER_LONGITUDE": 100.0}
    d = tt.outside_distance_m(lab, np.array([100.0, -2000.0, 100.0]), np.array([100.0, 100.0, 2000.0 + 8000.0]))
    np.testing.assert_allclose(d, [0.0, 1000.0, 4000.0])
    ppd = 593.0
    north, west = 40.0 + 0.12, 100.0 - 0.12
    n = int(0.24 * ppd) + 40
    grid = np.full((n, n), 100.0)
    r, c = np.mgrid[0:n, 0:n]
    line, sample = tt.latlon_pixel(lab, north - (r + 0.5) / ppd, west + (c + 0.5) / ppd)
    dist = tt.outside_distance_m(lab, line, sample)
    grid[(dist >= 2000) & (dist <= 6000)] = 300.0
    med, count = tt.far_ring(lab, grid, north, west, ppd)
    assert med == 300.0 and count > 100


@pytest.mark.parametrize("err", [ValueError("not a VICAR image"), ConnectionRefusedError(111, "refused")])
def test_themis_window_skips_a_bad_answer(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, err: Exception) -> None:
    """A map server answer that is not an image skips the site (None) instead of ending the run."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import fetch_site_thermal

    def bad(*args: object) -> np.ndarray:
        raise err

    monkeypatch.setattr(fetch_site_thermal, "get_map", bad)
    assert tt.themis_window(tmp_path / "x.npy", 0.0, 0.0, 1.0, 1.0, 10, 10) is None
    assert not (tmp_path / "x.npy").exists()


def test_partial_rows_resume(tmp_path: Path) -> None:
    """Rows written as they are measured are read back, so a stopped run starts where it left off."""
    part = tmp_path / "out.partial.csv"
    tt.append_row(part, {"name": "A", "difference": -3.0})
    tt.append_row(part, {"name": "B", "difference": 1.5})
    done = tt.read_partial(part)
    assert [r["name"] for r in done] == ["A", "B"] and done[0]["difference"] == -3.0
    assert tt.read_partial(tmp_path / "missing.csv") == []
