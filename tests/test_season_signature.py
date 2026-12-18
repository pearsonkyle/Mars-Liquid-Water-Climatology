"""Tests for scripts/season_signature.py."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "season_signature", Path(__file__).resolve().parents[1] / "scripts" / "season_signature.py"
)
ss = importlib.util.module_from_spec(_spec)
sys.modules["season_signature"] = ss
_spec.loader.exec_module(ss)


def test_value_at_season_and_local_time() -> None:
    steps, sols = 24, 10
    ls_sol = np.linspace(0, 90, sols)  # Ls at the start of each sol
    hour = np.tile(np.arange(steps), sols)
    sol = np.repeat(np.arange(sols), steps)
    series = (sol * 100 + hour).astype(float)[:, None]  # value tells which sol and hour it is
    v = ss.value_at(series, ls_sol, steps, ls=40.0, local_time=6.5)
    assert v[0] == pytest.approx(4 * 100 + 6.5)  # Ls 40 is sol 4; 6.5 h between steps 6 and 7


def test_fit_template_recovers_scale_and_offset() -> None:
    rng = np.random.default_rng(0)
    pred = rng.normal(0, 1, 200)
    meas = 0.7 * pred - 0.3 + rng.normal(0, 0.05, 200)
    r = ss.fit_template(meas, pred)
    assert r["scale"] == pytest.approx(0.7, abs=0.02)
    assert r["offset"] == pytest.approx(-0.3, abs=0.02)
    assert r["r2"] > 0.95


def test_templates_have_the_physical_signs() -> None:
    """A less inert surface is colder at night; ice 1 cm down warms the night; deep ice changes nothing."""
    m = ss.model_templates(np.array([40.0]), base_ti=210.0, fine_fraction=0.05, ice_depths=np.array([0.01, 2.0]),
                           years=2, steps_per_sol=24)
    pre_dawn = m["value"](lat=40.0, ls=150.0, local_time=5.0)
    assert pre_dawn["fine"] < 0
    assert pre_dawn["ice_0.01"] > 1.0
    assert abs(pre_dawn["ice_2"]) < 0.2


def test_group_chi2_prefers_the_right_shape() -> None:
    meas = np.array([-1.0, -0.5, -0.8, -0.6])
    err = np.full(4, 0.1)
    same_shape = 2 * meas
    other_shape = np.array([-1.0, 0.6, -1.2, 0.5])
    good, bad = ss.group_chi2(meas, err, same_shape), ss.group_chi2(meas, err, other_shape)
    assert good["chi2"] == pytest.approx(0, abs=1e-9) and good["scale"] == pytest.approx(0.5)
    assert bad["chi2"] > 50
    assert ss.group_chi2(meas, err, -meas)["scale"] == 0.0  # the wrong sign is not rescued by a negative factor



def test_group_of_vetting_and_strength() -> None:
    r = {"name": "A", "vetting": "candidate"}
    assert ss.group_of({"name": "A", "vetting": "yes"}, None) == "yes"
    assert ss.group_of(r, {"A": "strong"}) == "candidate strong"
    assert ss.group_of(r, {}) == "candidate unknown"


def test_hemisphere_surface_per_hemisphere() -> None:
    terr = [{"name": "N1", "lat": "40", "ti_other": "200", "difference": "-10", "vetting": "candidate"},
            {"name": "N2", "lat": "41", "ti_other": "220", "difference": "0", "vetting": "candidate"},
            {"name": "S1", "lat": "-40", "ti_other": "300", "difference": "-9", "vetting": "candidate"}]
    st = {"N1": "strong", "N2": "weak", "S1": "strong"}
    assert ss.hemisphere_surface(terr, 1, st) == (pytest.approx(210.0), pytest.approx(0.05))
    assert ss.hemisphere_surface(terr, -1, st) == (pytest.approx(300.0), pytest.approx(0.03))
    with pytest.raises(SystemExit):
        ss.hemisphere_surface(terr, -1, {"S1": "weak"})


def test_place_index_joins_repeat_images_of_one_place() -> None:
    lat = np.array([-29.80, -29.81, -29.79, -42.0, 40.0])
    lon = np.array([100.00, 100.01, 99.99, 10.0, 10.0])
    places = ss.place_index(lat, lon)
    assert sorted(len(p) for p in places) == [1, 1, 3]
    with pytest.raises(ValueError):
        ss.place_index(np.array([95.0]), np.array([0.0]))


def test_place_medians_counts_each_place_once() -> None:
    # sixteen images of one slope at -31 % should weigh as one place against four other places at -2 %
    values = np.array([-31.0] * 16 + [-2.0] * 4)
    places = [list(range(16))] + [[16 + k] for k in range(4)]
    m = ss.place_medians(values, places)
    assert m.tolist() == [-31.0, -2.0, -2.0, -2.0, -2.0]
    assert float(np.median(m)) == -2.0 and float(np.median(values)) == -31.0
