"""Tests for scripts/build_sky.py: the star file is read right and stars land where the frame puts them."""
import importlib.util
import json
import struct
from pathlib import Path

import numpy as np
import pytest

from marsclimate.frames import equatorial_to_mars_frame, mars_orbit_normal, mars_pole

_spec = importlib.util.spec_from_file_location(
    "build_sky", Path(__file__).resolve().parents[1] / "scripts" / "build_sky.py"
)
build_sky = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(build_sky)


def _star_file(rows: list[tuple[float, float, float, float | None]]) -> bytes:
    head = json.dumps({"count": len(rows)}).encode()
    head += b" " * (-len(head) % 4)
    body = b"".join(
        struct.pack("<ffhhI", ra, dec, round(v * 100), 32767 if bv is None else round(bv * 1000), i)
        for i, (ra, dec, v, bv) in enumerate(rows)
    )
    return b"ESLS" + struct.pack("<I", len(head)) + head + body


def _radec(v: np.ndarray) -> tuple[float, float]:
    return float(np.degrees(np.arctan2(v[1], v[0])) % 360), float(np.degrees(np.arcsin(v[2])))


def test_parse_and_build_put_the_pole_star_on_the_spin_axis(tmp_path: Path) -> None:
    pole_ra, pole_dec = _radec(mars_pole())
    normal_ra, normal_dec = _radec(mars_orbit_normal())
    stars = build_sky.parse_stars(_star_file([(pole_ra, pole_dec, 1.5, 0.65), (normal_ra, normal_dec, 3.0, None),
                                              (10.0, 10.0, 7.5, 0.0)]))
    assert stars.shape == (3, 4) and np.isnan(stars[1, 3])
    con = {"lines": {"X": [[pole_ra, pole_dec, normal_ra, normal_dec]]}, "labels": [["X", "Ex", 0.0, 0.0, 1]]}
    sky = build_sky.build(stars, con, maglim=6.0)
    xyz = np.array(sky["stars"]["xyz"]).reshape(-1, 3)
    assert len(xyz) == 2  # the V = 7.5 star is cut
    np.testing.assert_allclose(xyz[0], equatorial_to_mars_frame(mars_pole()), atol=2e-4)
    np.testing.assert_allclose(xyz[1], [0, 1, 0], atol=2e-4)
    assert sky["stars"]["bv"] == [0.65, None]
    assert len(sky["lines"]) == 1 and len(sky["lines"][0]) == 6
    assert sky["labels"][0][0] == "Ex"


def test_rejects_a_file_that_is_not_a_star_file() -> None:
    with pytest.raises(ValueError):
        build_sky.parse_stars(b"NOPE" + bytes(12))


def test_rejects_a_magnitude_limit_out_of_range() -> None:
    with pytest.raises(SystemExit):
        build_sky.main(["--maglim", "12"])
