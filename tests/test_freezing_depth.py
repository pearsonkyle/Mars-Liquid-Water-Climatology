"""Tests for scripts/freezing_depth.py.

Reference: the analytic damping of a periodic surface temperature wave in a uniform half-space,
amplitude ~ exp(-z / d) with skin depth d = sqrt(kappa P / pi) (Carslaw & Jaeger 1959, sec. 2.6).
In ice-cemented ground (thermal inertia 2000, rho c = 2e6) the annual skin depth is about 4.3 m.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "freezing_depth", Path(__file__).resolve().parents[1] / "scripts" / "freezing_depth.py"
)
fd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fd)


def test_deepest_crossing_interpolates_between_nodes() -> None:
    depth = np.array([0.0, 0.1, 0.2, 0.4])
    tmax = np.array([290.0, 280.0, 266.0, 240.0])
    assert fd.deepest_crossing(depth, tmax, 273.0) == pytest.approx(0.15)
    assert fd.deepest_crossing(depth, tmax, 300.0) == 0.0
    assert fd.deepest_crossing(depth, np.full(4, 280.0), 273.0) == pytest.approx(0.4)


def test_annual_skin_depth_matches_analytic() -> None:
    assert fd.annual_skin_depth(2000.0, 2.0e6) == pytest.approx(4.35, abs=0.05)


def test_deep_annual_wave_damps_like_a_half_space() -> None:
    # Below ~6 m the semiannual and shorter harmonics are gone; 8 years lets the start-up drift die away.
    res = fd.profile([40.0], 25.19, 251.0, 0.0934, ice_depth=0.0, years=8, steps=24, bottom=40.0)
    d = fd.annual_skin_depth(2000.0, 2.0e6)
    z = res["depth_m"]
    i6, i12 = int(np.argmin(abs(z - 6.0))), int(np.argmin(abs(z - 12.0)))
    ratio = res["swing_K"][i12, 0] / res["swing_K"][i6, 0]
    assert ratio == pytest.approx(np.exp(-(z[i12] - z[i6]) / d), rel=0.1)


@pytest.mark.parametrize("bad", [{"lat": 95.0}, {"obliquity": 70.0}, {"depth": 0.5}])
def test_input_validation(bad: dict) -> None:
    args = {"lat": 40.0, "obliquity": 25.0, "depth": 15.0} | bad
    with pytest.raises(ValueError):
        fd.check_inputs([args["lat"]], [args["obliquity"]], args["depth"])
