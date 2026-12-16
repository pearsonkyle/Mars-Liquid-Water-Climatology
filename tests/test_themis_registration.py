"""Tests for scripts/themis_registration.py."""
import importlib.util
import sys
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location(
    "themis_registration", Path(__file__).resolve().parents[1] / "scripts" / "themis_registration.py"
)
tr = importlib.util.module_from_spec(_spec)
sys.modules["themis_registration"] = tr
_spec.loader.exec_module(tr)


def test_profile_groups_by_shift_distance() -> None:
    by = {(0, 0): [-1.0, -1.2], (1, 0): [-0.8], (0, -1): [-0.6], (1, 1): [-0.7], (0, 8): [-0.1, 0.1]}
    p = tr.profile(by)
    assert [x["shift_px"] for x in p] == [0, 1, 8]
    assert p[0]["median"] == pytest.approx(-1.1) and p[1]["n"] == 3 and p[2]["median"] == pytest.approx(0.0)
    assert (0, 0) in tr.SHIFTS and (0, 32) in tr.SHIFTS
