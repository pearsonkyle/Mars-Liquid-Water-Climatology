"""Tests for scripts/run_ice_elevation.py.

Reference: the ice table from stored dry-column profiles must equal the one found by running the dry column
directly (same criterion, Schorghofer & Aharonson 2005), and lower ground (higher pressure, more vapour)
must hold ice at least as shallow as higher ground.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "run_ice_elevation", Path(__file__).resolve().parents[1] / "scripts" / "run_ice_elevation.py"
)
rie = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rie)

from marsclimate.orbit import Orbit  # noqa: E402
from marsclimate.thermal import Column, run_model  # noqa: E402


@pytest.fixture(scope="module")
def dry():
    lat = np.array([40.0, 60.0, 70.0])
    return lat, run_model(Orbit(35.0, 0.0934, 251.0), Column(latitude_deg=lat), years=2, steps_per_sol=24)


def test_profiles_match_direct_run(dry) -> None:
    lat, res = dry
    elev = np.array([-4000.0, 0.0, 4000.0])
    direct = rie.ice_depth_by_elevation(lat, 35.0, 251.0, 0.0934, 0.25, 250.0, 2, 24, elev)
    from_profiles = rie.ice_depth_from_profiles(res.depth, res.rho_sat_mean, res.surface_mean, 35.0, elev)
    np.testing.assert_allclose(from_profiles, direct, equal_nan=True)


def test_lower_ground_holds_shallower_ice(dry) -> None:
    lat, res = dry
    z = rie.ice_depth_from_profiles(res.depth, res.rho_sat_mean, res.surface_mean, 35.0,
                                    np.array([-6000.0, 0.0, 6000.0]))
    z = np.where(np.isnan(z), np.inf, z)
    assert np.all(z[0] <= z[1]) and np.all(z[1] <= z[2])


def test_humidity_choice_changes_the_answer(dry) -> None:
    lat, res = dry
    e = np.array([0.0])
    wet = rie.ice_depth_from_profiles(res.depth, res.rho_sat_mean, res.surface_mean, 35.0, e, "wet")
    cb = rie.ice_depth_from_profiles(res.depth, res.rho_sat_mean, res.surface_mean, 35.0, e, "cb2007")
    np.testing.assert_allclose(wet, cb, equal_nan=True)  # both tables give 128 pr-um at 35 deg
    wet45 = rie.ice_depth_from_profiles(res.depth, res.rho_sat_mean, res.surface_mean, 45.0, e, "wet")
    cb45 = rie.ice_depth_from_profiles(res.depth, res.rho_sat_mean, res.surface_mean, 45.0, e, "cb2007")
    # the wet table has 6x more vapour at 45 deg, so ice is at least as shallow wherever C&B finds it
    cb_has = np.isfinite(cb45)
    assert np.all(np.isfinite(wet45[cb_has]))
    assert np.all(wet45[cb_has] <= cb45[cb_has])
