"""Tests for scripts/regional_water.py (no network)."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "regional_water", Path(__file__).resolve().parents[1] / "scripts" / "regional_water.py"
)
rw = importlib.util.module_from_spec(_spec)
sys.modules["regional_water"] = rw
_spec.loader.exec_module(rw)


def test_weighted_median_equals_repeated_values() -> None:
    x = np.array([1.0, 2.0, 3.0, 10.0])
    w = np.array([1, 3, 1, 1])
    assert rw.weighted_median(x, w) == np.median(np.repeat(x, w))
    assert rw.weighted_median(x, np.ones(4)) == pytest.approx(2.0, abs=1.0)


def test_latitude_weights_match_the_target_distribution() -> None:
    rng = np.random.default_rng(0)
    target = rng.uniform(38, 42, 500)
    control = rng.uniform(30, 50, 5000)
    w = rw.latitude_weights(control, target, width=1.0)
    assert np.all(w[(control < 38) | (control >= 42)] == 0)
    assert np.average(control, weights=w) == pytest.approx(40.0, abs=0.2)


def test_sample_grid_reads_the_right_cell() -> None:
    grid = np.arange(18 * 36, dtype=float).reshape(18, 36)  # 0.1 pixels a degree: 10 degree cells
    assert rw.sample_grid(grid, 85.0, 5.0) == 0.0
    assert rw.sample_grid(grid, -85.0, 355.0) == 18 * 36 - 1
    assert rw.sample_grid(grid, 85.0, -5.0) == 35.0  # west longitudes wrap to 355 E


def test_block_bootstrap_widens_for_clustered_points() -> None:
    rng = np.random.default_rng(2)
    # 20 cells, each holding 30 copies of one value: the effective sample is 20, not 600
    cells = np.repeat(np.arange(20), 30)
    x = np.repeat(rng.normal(0, 1, 20), 30)
    lo, hi = rw.block_bootstrap_median(x, np.ones_like(x), cells, seed=1)
    naive = np.percentile([np.median(rng.choice(x, x.size)) for _ in range(500)], [16, 84])
    assert hi - lo > 2 * (naive[1] - naive[0])


def test_glacial_host_titles() -> None:
    assert rw.is_glacial_host("Lineated valley fill in Deuteronilus Mensae")
    assert not rw.is_glacial_host("Brain terrain on lobate debris apron")
    assert not rw.is_glacial_host("Crater on rim of Tithonium Chasma")


def test_ring_median_skips_the_centre() -> None:
    grid = np.full((180 * 20, 360 * 20), 1.0)  # 20 pixels a degree, about 3 km
    r, c = int((90 - 40) * 20), int(100 * 20)
    grid[r - 2:r + 3, c - 2:c + 3] = 9.0  # the site itself, within about 7 km
    assert rw.sample_grid(grid, 40.0 - 0.025, 100.025) == 9.0
    assert rw.ring_median(grid, 40.0, 100.0) == 1.0
