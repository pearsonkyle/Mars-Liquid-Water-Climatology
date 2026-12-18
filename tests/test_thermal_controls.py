"""Tests for scripts/thermal_controls.py: control sites for the THEMIS and TES inertia maps."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "thermal_controls", Path(__file__).resolve().parents[1] / "scripts" / "thermal_controls.py"
)
tc = importlib.util.module_from_spec(_spec)
sys.modules["thermal_controls"] = tc
_spec.loader.exec_module(tc)


def test_read_dundas_maps_status(tmp_path: Path) -> None:
    (tmp_path / "TableS1_final.csv").write_text(
        "Site ID,Reference image,Status,CRISM?,Latitude,Longitude\n"
        "Scarp A,ESP_1,C,Y,-56.6,114\nScarp B,ESP_2,P,N,55.0,-60\n"
    )
    (tmp_path / "TableS4_final.csv").write_text(
        "Site ID,Latitude,Longitude,Ice exposure?,D_icy,D_nonicy\n"
        "Site 1,45.0,10,Yes,5,x\nSite 2,44.0,20,No,x,7\nSite 3,43.0,30,Probable,4,x\n"
    )
    rows = tc.read_dundas(tmp_path)
    got = {(r["name"], r["kind"], r["status"]) for r in rows}
    assert got == {("Scarp A", "ice scarp", "icy"), ("Scarp B", "ice scarp", "possible"),
                   ("Site 1", "new crater", "icy"), ("Site 2", "new crater", "no"),
                   ("Site 3", "new crater", "possible")}
    assert {r["lon"] for r in rows if r["name"] == "Scarp B"} == {300.0}


def test_read_dundas_rejects_unknown_status(tmp_path: Path) -> None:
    (tmp_path / "TableS1_final.csv").write_text("Site ID,Status,Latitude,Longitude\nA,Z,50,1\n")
    (tmp_path / "TableS4_final.csv").write_text("Site ID,Latitude,Longitude,Ice exposure?\n")
    with pytest.raises(SystemExit):
        tc.read_dundas(tmp_path)


def test_stratified_difference_finds_shift_within_latitude() -> None:
    rng = np.random.default_rng(1)
    lat_a = rng.uniform(40, 55, 60)
    lat_b = rng.uniform(40, 55, 80)
    trend = lambda lat: 200 + 8 * (lat - 40)  # noqa: E731
    a = trend(lat_a) + 50 + rng.normal(0, 10, lat_a.size)
    b = trend(lat_b) + rng.normal(0, 10, lat_b.size)
    r = tc.stratified_difference(a, lat_a, b, lat_b, n_perm=2000)
    assert r["difference"] == pytest.approx(50, abs=8)
    assert r["p"] < 0.01


def test_stratified_difference_ignores_latitude_confounding() -> None:
    # a sits at higher latitude where values are higher; with no shift inside a bin there is no difference.
    rng = np.random.default_rng(2)
    lat_a = rng.uniform(50, 60, 80)
    lat_b = rng.uniform(40, 60, 160)
    a = 100 + 10 * lat_a + rng.normal(0, 5, lat_a.size)
    b = 100 + 10 * lat_b + rng.normal(0, 5, lat_b.size)
    assert np.median(a) - np.median(b) > 40  # the raw medians are confounded
    r = tc.stratified_difference(a, lat_a, b, lat_b, width=1.0, n_perm=2000)
    assert abs(r["difference"]) < 5
    assert r["p"] > 0.05


def test_stratified_difference_needs_shared_bins() -> None:
    r = tc.stratified_difference(np.ones(5), np.full(5, 10.0), np.ones(5), np.full(5, 50.0))
    assert r["n_bins"] == 0 and np.isnan(r["difference"])


def test_predicted_apparent_limits() -> None:
    # deep ice is invisible to the night (apparent = dry); ice at 1 cm raises it (ice_signature's table).
    out = tc.predicted_apparent(40.0, 0.24, 200.0, [1.0, 0.01], hour=2.0, years=2)
    assert out[0] == pytest.approx(200.0, rel=0.05)
    assert out[1] > 300.0


def test_sites_input_validation(tmp_path: Path) -> None:
    p = tmp_path / "c.csv"
    p.write_text("name,kind,lat,lon,published_ti\nX,landing site,95,0,200\n")
    with pytest.raises(SystemExit):
        tc.read_published(p)


def test_day_apparent_inverts_a_decreasing_curve() -> None:
    ti = np.array([100.0, 200.0, 400.0])
    t_hom = np.array([[300.0, 290.0, 280.0], [300.0, 300.0, 280.0]])  # second sol not strictly decreasing
    got = tc.day_apparent_ti(t_hom, ti, np.array([290.0, 290.0]))
    assert got[0] == pytest.approx(200.0)
    assert np.isnan(got[1])


def test_layered_ice_lowers_night_and_raises_day() -> None:
    # Ice two skin depths down: the night reads below the dry soil, the day above (Phoenix's TES signature).
    night = tc.predicted_apparent(68.0, 0.2, 293.0, [5.0, 0.046], hour=2.0, years=2)
    day = tc.predicted_apparent(68.0, 0.2, 293.0, [5.0, 0.046], hour=14.0, years=2)
    assert night[1] < night[0] - 50
    assert day[1] > day[0] + 30
