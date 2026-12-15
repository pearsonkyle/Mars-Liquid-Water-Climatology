"""Tests for scripts/surface_temperature.py."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "surface_temperature", Path(__file__).resolve().parents[1] / "scripts" / "surface_temperature.py"
)
surface_temperature = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(surface_temperature)


def test_table_rows_and_dust_narrows_the_daily_range() -> None:
    rows = surface_temperature.surface_table(
        latitudes=[0.0], obliquity=25.19, ls_perihelion=251.0, eccentricity=0.0934,
        albedo=0.25, inertia=250.0, scenarios=["none", "storm"], years=1, steps=24)
    assert [r["dust"] for r in rows] == ["none", "storm"]
    clear, storm = rows
    for r in rows:
        assert 120.0 < r["t_min"] < r["t_mean"] < r["t_max"] < 330.0
    assert storm["t_max"] - storm["t_min"] < clear["t_max"] - clear["t_min"]
    assert storm["tau"] == 3.0 and clear["tau"] == 0.0


def test_parse_rejects_bad_latitude() -> None:
    with pytest.raises(SystemExit):
        surface_temperature.parse_args(["--lat", "95"])
    args = surface_temperature.parse_args(["--lat", "40", "-40", "--dust", "clear", "dusty"])
    np.testing.assert_allclose(args.lat, [40, -40])
