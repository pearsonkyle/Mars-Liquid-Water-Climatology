"""Tests for scripts/themis_calibration.py."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "themis_calibration", Path(__file__).resolve().parents[1] / "scripts" / "themis_calibration.py"
)
tc = importlib.util.module_from_spec(_spec)
sys.modules["themis_calibration"] = tc
_spec.loader.exec_module(tc)


def test_summarize_groups_and_robust_scatter() -> None:
    rng = np.random.default_rng(0)
    resid = np.concatenate([rng.normal(-2, 1, 400), rng.normal(3, 1, 400), [50.0] * 5])
    keys = [("dawn", 0)] * 400 + [("dusk", 90)] * 400 + [("dusk", 270)] * 5
    s = tc.summarize(resid, keys)
    assert [g["time"] for g in s["groups"]] == ["dawn", "dusk"]  # the 5-image group is left out
    assert s["groups"][0]["median"] == pytest.approx(-2, abs=0.2)
    assert s["groups"][1]["mad_sigma"] == pytest.approx(1, abs=0.15)


def test_site_model_dust_warms_the_night() -> None:
    series, ls_sol, sps = tc.site_model(np.array([40.0]), np.array([0.25]), np.array([200.0]), tau=0.0, years=1,
                                        steps_per_sol=24)
    dusty, _, _ = tc.site_model(np.array([40.0]), np.array([0.25]), np.array([200.0]), tau=1.0, years=1,
                                steps_per_sol=24)
    pre_dawn = np.arange(series.shape[0]) % sps == 5
    assert dusty[pre_dawn].mean() > series[pre_dawn].mean()
    assert ls_sol.size == series.shape[0] // sps


def test_apparent_ti_from_night() -> None:
    grid = np.array([50.0, 100.0, 200.0, 400.0])
    curve = np.array([150.0, 160.0, 170.0, 180.0])
    assert tc.apparent_ti_from_night(170.0, curve, grid) == pytest.approx(200.0)
    assert np.isnan(tc.apparent_ti_from_night(140.0, curve, grid))


def test_night_fit_sites_replace_inertia_and_keep_only_fitted() -> None:
    sites = [{"name": "A", "thermal_inertia": "300", "ti_source": "THEMIS 100 m, 5 km median", "lat": "40"},
             {"name": "B", "thermal_inertia": "250", "ti_source": "THEMIS 100 m, 5 km median", "lat": "41"}]
    fits = [{"name": "A", "ti_this_model": "190"}]
    out = tc.night_fit_sites(sites, fits)
    assert out == [{"name": "A", "thermal_inertia": "190", "ti_source": tc.NIGHT_FIT_SOURCE, "lat": "40"}]
    assert sites[0]["thermal_inertia"] == "300"
