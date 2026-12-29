"""Tests for scripts/surface_contrast_fit.py."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "surface_contrast_fit", Path(__file__).resolve().parents[1] / "scripts" / "surface_contrast_fit.py"
)
scf = importlib.util.module_from_spec(_spec)
sys.modules["surface_contrast_fit"] = scf
_spec.loader.exec_module(scf)


def test_emissivity_template_is_the_planck_derivative() -> None:
    """B(T_b) = eps B(T) at 12.57 um: a 1% lower emissivity at 180 K reads 0.284 K colder (direct inversion)."""
    t = 180.0
    tb = scf.brightness_from_emissivity(t, 0.99)
    c2, lam = 14387.77, 12.57
    exact = c2 / lam / np.log(1 + (np.exp(c2 / (lam * t)) - 1) / 0.99)
    assert tb == pytest.approx(exact, abs=1e-9)
    assert scf.emissivity_template(t, -0.01) == pytest.approx(exact - t, rel=0.02)
    assert scf.emissivity_template(t, -0.01) == pytest.approx(-0.284, abs=0.005)


def test_joint_fit_recovers_amplitudes() -> None:
    rng = np.random.default_rng(1)
    n = 12
    templates = {"inertia": rng.normal(0, 1, n), "emissivity": rng.normal(-0.3, 0.05, n),
                 "albedo": rng.normal(-0.5, 0.4, n)}
    truth = {"inertia": 0.6, "emissivity": 1.5, "albedo": -0.8}
    meas = sum(truth[k] * templates[k] for k in truth) + rng.normal(0, 0.01, n)
    r = scf.joint_fit(meas, np.full(n, 0.01), templates)
    for k, v in truth.items():
        assert r["amplitude"][k] == pytest.approx(v, abs=0.1)
    assert r["chi2"] < 3 * (n - 3)


def test_group_of_follows_themis_local_times() -> None:
    """THEMIS images sit near 4-7 h and 16-20 h: dawn images are morning, early evening is evening."""
    assert scf.group_of(7.1, 45.0) == ("morning", 0)
    assert scf.group_of(16.5, 100.0) == ("afternoon", 90)
    assert scf.group_of(19.5, 200.0) == ("evening", 180)
    assert scf.group_of(4.0, 359.0) == ("predawn", 270)


def test_profile_bound_matches_the_linear_error() -> None:
    """With one amplitude held on a grid and the others refitted, delta chi^2 = 4 is the 2 sigma interval."""
    rng = np.random.default_rng(2)
    n = 10
    templates = {"inertia": rng.normal(0, 1, n), "emissivity": rng.normal(-0.4, 0.1, n)}
    meas = 0.5 * templates["inertia"] + 0.3 * templates["emissivity"]
    err = np.full(n, 0.05)
    lin = scf.joint_fit(meas, err, templates)
    lo, hi = scf.profile_bound(meas, err, templates, "emissivity", np.linspace(-5, 5, 2001))
    assert lo == pytest.approx(lin["amplitude"]["emissivity"] - 2 * lin["error"]["emissivity"], abs=0.01)
    assert hi == pytest.approx(lin["amplitude"]["emissivity"] + 2 * lin["error"]["emissivity"], abs=0.01)
