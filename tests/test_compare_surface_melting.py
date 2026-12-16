"""Tests for scripts/compare_surface_melting.py.

References: Richardson & Mischna (2005) and Haberle et al. (2001) find that today the daytime surface maximum
passes 273 K over much of the low latitudes, and that perihelion in northern summer (o25_pe) pushes surface
melting conditions about 15 degrees farther north than a circular orbit. The model is checked for the same signs.
"""
import importlib.util
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location(
    "compare_surface_melting", Path(__file__).resolve().parents[1] / "scripts" / "compare_surface_melting.py"
)
csm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(csm)


def test_todays_low_latitudes_pass_273_k_at_the_surface() -> None:
    s = csm.surface_melt([0.0, 20.0], 25.19, 251.0, years=2, steps=24)
    assert all(t > 273.0 for t in s["surface_max_K"])
    assert all(n > 50 for n in s["sols_above_273"])


def test_northern_summer_perihelion_warms_the_north() -> None:
    today = csm.surface_melt([40.0, 50.0], 25.19, 251.0, years=2, steps=24)
    flipped = csm.surface_melt([40.0, 50.0], 25.19, 71.0, years=2, steps=24)
    for a, b in zip(today["surface_max_K"], flipped["surface_max_K"], strict=True):
        assert b > a + 10.0
    assert flipped["sols_above_273"][1] > today["sols_above_273"][1]


def test_sols_and_hours_are_consistent() -> None:
    s = csm.surface_melt([40.0], 45.0, 71.0, years=1, steps=24)
    # every hour above 273 K belongs to a sol whose maximum passed 273 K
    assert s["hours_above_273"][0] <= s["sols_above_273"][0] * 24.7
    assert s["sols_above_273"][0] <= 669


def test_rejects_bad_input() -> None:
    with pytest.raises(ValueError):
        csm.surface_melt([95.0], 25.0, 251.0)
    with pytest.raises(ValueError):
        csm.surface_melt([40.0], 120.0, 251.0)
    with pytest.raises(SystemExit):
        csm.main(["--years", "0"])
