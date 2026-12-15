"""Tests for helpers in scripts/run_freeze_thaw.py."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "run_freeze_thaw", Path(__file__).resolve().parents[1] / "scripts" / "run_freeze_thaw.py"
)
run_freeze_thaw = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(run_freeze_thaw)


def test_deepest_above() -> None:
    depth = np.array([0.0, 0.1, 0.2])
    t_max = np.array([[280.0, 260.0], [275.0, 255.0], [270.0, 250.0]])
    out = run_freeze_thaw.deepest_above(depth, t_max, 273.0)
    assert out[0] == 0.1
    assert np.isnan(out[1])


def test_dust_from_args() -> None:
    assert run_freeze_thaw.dust_from_args("none", None) is None
    assert run_freeze_thaw.dust_from_args("storm", None).tau == 3.0
    assert run_freeze_thaw.dust_from_args("clear", 0.7).tau == 0.7  # --tau wins
    assert run_freeze_thaw.dust_from_args("storm", 0.0) is None
    with pytest.raises(SystemExit):
        run_freeze_thaw.dust_from_args("none", -1.0)
