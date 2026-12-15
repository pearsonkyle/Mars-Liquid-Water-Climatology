"""Tests for marsclimate.frames: the star sky in the frame the explorer draws Mars in.

Independent references: Mars's obliquity today (25.19 deg, Allison & McEwen 2000), the season of perihelion
(Ls_p = 251.000 deg at 2000, Mars24 technical notes after Allison & McEwen 2000) and the longitude of perihelion
(336.06 deg, Standish & Williams JPL elements).
The frame is built only from the IAU pole and the orbit's node and inclination, so these are real checks.
"""
import numpy as np
import pytest

from marsclimate.frames import (
    MARS_OBLIQUITY_TODAY,
    equatorial_to_mars_frame,
    mars_frame,
    mars_orbit_normal,
    mars_pole,
    radec_to_vector,
    sun_direction,
)


def test_radec_to_vector_axes() -> None:
    np.testing.assert_allclose(radec_to_vector(0.0, 0.0), [1, 0, 0], atol=1e-12)
    np.testing.assert_allclose(radec_to_vector(90.0, 0.0), [0, 1, 0], atol=1e-12)
    np.testing.assert_allclose(radec_to_vector(123.0, 90.0), [0, 0, 1], atol=1e-12)


def test_pole_and_orbit_give_todays_obliquity() -> None:
    angle = np.degrees(np.arccos(mars_pole() @ mars_orbit_normal()))
    assert angle == pytest.approx(25.19, abs=0.02)
    assert MARS_OBLIQUITY_TODAY == pytest.approx(angle, abs=1e-9)


def test_frame_is_orthonormal_and_right_handed() -> None:
    m = mars_frame()
    np.testing.assert_allclose(m @ m.T, np.eye(3), atol=1e-12)
    assert np.linalg.det(m) == pytest.approx(1.0, abs=1e-12)


def test_pole_tilts_toward_plus_x() -> None:
    """The explorer tilts the spin axis from +y toward +x, where the Sun stands at Ls 90."""
    p = equatorial_to_mars_frame(mars_pole())
    eps = np.radians(MARS_OBLIQUITY_TODAY)
    np.testing.assert_allclose(p, [np.sin(eps), np.cos(eps), 0.0], atol=1e-12)


def test_sun_direction_follows_the_seasons() -> None:
    p = equatorial_to_mars_frame(mars_pole())
    # Sun on the equator at the equinoxes, at +/- obliquity at the solstices
    for ls, dec in [(0, 0.0), (90, MARS_OBLIQUITY_TODAY), (180, 0.0), (270, -MARS_OBLIQUITY_TODAY)]:
        got = np.degrees(np.arcsin(sun_direction(ls) @ p))
        assert got == pytest.approx(dec, abs=1e-9)
    # the Sun moves east (counterclockwise seen from the orbit's north) as Ls grows
    a, b = sun_direction(10.0), sun_direction(11.0)
    assert np.cross(a, b)[1] > 0


def test_perihelion_season_matches_published() -> None:
    """Mars is at perihelion (longitude 336.06 deg in the J2000 ecliptic) when Ls = 251.00 deg (Mars24)."""
    lon, node, inc = np.radians([336.05637, 49.55954, 1.84969])
    omega = lon - node
    peri_ecl = np.array([
        np.cos(node) * np.cos(omega) - np.sin(node) * np.sin(omega) * np.cos(inc),
        np.sin(node) * np.cos(omega) + np.cos(node) * np.sin(omega) * np.cos(inc),
        np.sin(omega) * np.sin(inc),
    ])
    eps = np.radians(23.4392911)
    rot = np.array([[1, 0, 0], [0, np.cos(eps), -np.sin(eps)], [0, np.sin(eps), np.cos(eps)]])
    sun_from_mars = equatorial_to_mars_frame(-(rot @ peri_ecl))
    ls = np.degrees(np.arctan2(sun_from_mars[0], sun_from_mars[2])) % 360
    assert ls == pytest.approx(251.000, abs=0.05)


def test_rejects_bad_input() -> None:
    with pytest.raises(ValueError):
        radec_to_vector(0.0, 91.0)
    with pytest.raises(ValueError):
        equatorial_to_mars_frame(np.zeros(3))
