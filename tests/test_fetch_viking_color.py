"""Tests for scripts/fetch_viking_color.py (no network: only the resampling and the input checks)."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "fetch_viking_color", Path(__file__).resolve().parents[1] / "scripts" / "fetch_viking_color.py"
)
viking = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(viking)


def test_block_mean_averages_each_block() -> None:
    row = np.arange(2 * 8, dtype=float).reshape(2, 8)
    np.testing.assert_allclose(viking.block_mean(row, 4), [[1.5, 5.5], [9.5, 13.5]])
    with pytest.raises(ValueError):
        viking.block_mean(row, 3)


def test_sample_rows_take_the_centre_of_each_output_row() -> None:
    assert viking.sample_rows(46080, 2304)[:2] == [10, 30]
    assert viking.sample_rows(10, 10) == list(range(10))
    with pytest.raises(ValueError):
        viking.sample_rows(10, 11)


def test_source_width_divides_into_blocks() -> None:
    assert viking.SOURCE_WIDTH % viking.BLOCK == 0


def test_rejects_a_bad_width() -> None:
    with pytest.raises(SystemExit):
        viking.main(["--width", "100"])
    with pytest.raises(SystemExit):
        viking.main(["--width", "1001"])
