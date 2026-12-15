"""Tests for scripts/make_normal_map.py: slopes on the sphere become the right tangent-space normals."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "make_normal_map", Path(__file__).resolve().parents[1] / "scripts" / "make_normal_map.py"
)
nm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nm)

R = nm.MARS_RADIUS_M


def test_flat_ground_points_straight_up() -> None:
    n = nm.normals(np.zeros((18, 36)), exaggeration=10.0)
    np.testing.assert_allclose(n[..., 0], 0, atol=1e-12)
    np.testing.assert_allclose(n[..., 1], 0, atol=1e-12)
    np.testing.assert_allclose(n[..., 2], 1, atol=1e-12)


def test_ground_rising_east_tilts_the_normal_west_by_the_slope() -> None:
    rows, cols, slope = 18, 360, 0.2
    dlon = 2 * np.pi / cols
    lat = np.radians(90 - (np.arange(rows) + 0.5) * 180 / rows)
    # z rises by the same height per degree of longitude on every row, so the slope along a parallel is
    # slope / cos(lat): steeper toward the poles, where a degree of longitude is shorter
    z = slope * R * dlon * np.arange(cols)[None, :] * np.ones((rows, 1))
    n = nm.normals(z, exaggeration=1.0)
    mid = n[:, cols // 2]  # away from the wrap at 180°
    s = slope / np.cos(lat)
    np.testing.assert_allclose(mid[:, 0], -s / np.sqrt(1 + s**2), rtol=1e-9)
    np.testing.assert_allclose(mid[:, 1], 0, atol=1e-12)


def test_ground_rising_north_tilts_the_normal_south() -> None:
    rows, cols, slope = 180, 36, 0.1
    dlat = np.pi / rows
    z = -slope * R * dlat * np.arange(rows)[:, None] * np.ones((1, cols))  # row 0 is north, so z rises northward
    n = nm.normals(z, exaggeration=2.0)
    s = 2.0 * slope
    np.testing.assert_allclose(n[rows // 2, :, 1], -s / np.sqrt(1 + s**2), rtol=1e-9)
    np.testing.assert_allclose(n[rows // 2, :, 0], 0, atol=1e-12)


def test_longitude_wraps_without_a_seam() -> None:
    z = np.zeros((10, 40))
    z[:, 0] = 100.0  # a ridge on the first column: its neighbours across the seam must see it
    n = nm.normals(z, exaggeration=1.0)
    assert n[5, -1, 0] < 0 and n[5, 1, 0] > 0


def test_encode_maps_minus_one_to_one_onto_bytes() -> None:
    rgb = nm.encode(np.array([[[0.0, 0.0, 1.0], [-1.0, 1.0, 0.0]]]))
    assert rgb.dtype == np.uint8
    assert rgb[0, 0].tolist() == [128, 128, 255]
    assert rgb[0, 1].tolist() == [0, 255, 128]


def test_rejects_bad_options() -> None:
    with pytest.raises(SystemExit):
        nm.main(["--width", "100"])
    with pytest.raises(SystemExit):
        nm.main(["--exaggeration", "0"])
