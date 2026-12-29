"""Tests for scripts/ice_signature.py: apparent thermal inertia of ice under dry soil."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "ice_signature", Path(__file__).resolve().parents[1] / "scripts" / "ice_signature.py"
)
isg = importlib.util.module_from_spec(_spec)
sys.modules["ice_signature"] = isg
_spec.loader.exec_module(isg)

TI = np.geomspace(60, 3000, 14)


@pytest.fixture(scope="module")
def run() -> dict:
    return isg.night_temperatures(lat=40.0, albedo=0.25, ti_values=TI, ice_depths=np.array([0.0, 3.0]),
                                  dry_ti=200.0, years=2, steps_per_sol=24)


def test_night_temperature_rises_with_inertia(run: dict) -> None:
    warm = run["t_hom"][run["usable"]][:, TI <= 1500]
    assert np.all(np.diff(warm, axis=1) > 0)


def test_deep_ice_reads_as_the_dry_soil(run: dict) -> None:
    """Ice 3 m down is ~60 diurnal skin depths below the surface: the night reads as homogeneous TI 200."""
    app = isg.apparent_ti(run["t_hom"], TI, run["t_layer"][:, 1])[run["usable"]]
    assert np.nanmedian(app) == pytest.approx(200, rel=0.05)


def test_ice_at_the_surface_reads_as_ice(run: dict) -> None:
    """A half-space's surface temperature depends on k, rho and c only through the inertia (analytic)."""
    app = isg.apparent_ti(run["t_hom"], TI, run["t_layer"][:, 0])[run["usable"]]
    assert np.nanmedian(app) == pytest.approx(2000, rel=0.08)


def test_apparent_ti_inverts_the_curve() -> None:
    t_hom = np.array([[150.0, 160.0, 175.0, 190.0]])
    ti = np.array([100.0, 200.0, 400.0, 800.0])
    assert isg.apparent_ti(t_hom, ti, np.array([175.0]))[0] == pytest.approx(400)
    assert np.isnan(isg.apparent_ti(t_hom, ti, np.array([140.0]))[0])


def test_rejects_bad_input() -> None:
    with pytest.raises(ValueError):
        isg.night_temperatures(lat=95, albedo=0.25, ti_values=TI, ice_depths=np.array([0.1]), dry_ti=200)
    with pytest.raises(ValueError):
        isg.night_temperatures(lat=40, albedo=0.25, ti_values=TI, ice_depths=np.array([-0.1]), dry_ti=200)


def test_layered_ground_follows_the_two_layer_admittance() -> None:
    """Analytic reference: the diurnal wave at the surface of a layer over a half-space has the effective
    inertia I1 (1 + R e^{-2qd}) / (1 - R e^{-2qd}), R = (I2 - I1) / (I2 + I1), q = (1 + i) / skin depth.
    Ice 1 cm down reads well above the dry soil, ice about two skin depths down (5 cm) reads below it
    (the reflected wave returns out of phase), and ice 0.3 m down is invisible."""
    depths = np.array([0.01, 0.05, 0.3])
    r = isg.night_temperatures(lat=40.0, albedo=0.25, ti_values=TI, ice_depths=depths, dry_ti=200.0,
                               years=2, steps_per_sol=24)
    analytic = isg.two_layer_inertia(200.0, 2000.0, depths)
    model = [np.nanmedian(isg.apparent_ti(r["t_hom"], TI, r["t_layer"][:, k])[r["usable"]]) for k in range(3)]
    assert analytic[0] > 300 and model[0] > 300
    assert analytic[1] < 200 and model[1] < 200
    assert analytic[2] == pytest.approx(200, rel=0.01) and model[2] == pytest.approx(200, rel=0.03)
