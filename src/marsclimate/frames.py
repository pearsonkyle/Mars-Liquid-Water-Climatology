"""The star sky in the frame the explorer draws Mars in.

The explorer puts the orbit's north on +y and the Sun's direction at northern summer solstice (Ls 90) on +x,
so the spin axis tilts from +y toward +x by the obliquity. This module turns J2000 equatorial star positions
into that frame, with today's pole and orbit, so the stars behind the planet are the real ones.

Sources
-------
Pole: IAU WGCCRE 2009 (Archinal et al. 2011), alpha0 = 317.68143, delta0 = 52.88650 deg at J2000.
Orbit: JPL approximate elements for 1800-2050 (Standish & Williams), J2000 ecliptic:
    inclination 1.84969142 deg, longitude of ascending node 49.55953891 deg.
Ecliptic obliquity at J2000: 23.4392911 deg (IAU 1980).
"""
from __future__ import annotations

import numpy as np

POLE_RA_DEG = 317.68143
POLE_DEC_DEG = 52.88650
ORBIT_INCLINATION_DEG = 1.84969142
ORBIT_NODE_DEG = 49.55953891
ECLIPTIC_OBLIQUITY_DEG = 23.4392911


def radec_to_vector(ra_deg: float, dec_deg: float) -> np.ndarray:
    """Unit vector of a J2000 right ascension and declination (degrees)."""
    if not -90.0 <= dec_deg <= 90.0:
        raise ValueError(f"declination must be within ±90°, got {dec_deg}")
    ra, dec = np.radians([ra_deg, dec_deg])
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def mars_pole() -> np.ndarray:
    """Mars's north spin pole, J2000 equatorial unit vector."""
    return radec_to_vector(POLE_RA_DEG, POLE_DEC_DEG)


def mars_orbit_normal() -> np.ndarray:
    """North normal of Mars's orbit, J2000 equatorial unit vector."""
    i, node, eps = np.radians([ORBIT_INCLINATION_DEG, ORBIT_NODE_DEG, ECLIPTIC_OBLIQUITY_DEG])
    n_ecl = np.array([np.sin(i) * np.sin(node), -np.sin(i) * np.cos(node), np.cos(i)])
    rot = np.array([[1, 0, 0], [0, np.cos(eps), -np.sin(eps)], [0, np.sin(eps), np.cos(eps)]])
    return rot @ n_ecl


def mars_frame() -> np.ndarray:
    """Rows are the explorer's x, y, z axes as J2000 equatorial unit vectors.

    y is the orbit normal, x the Sun's direction from Mars at Ls 90 (the pole projected onto the orbit
    plane), z = x × y, which is the Sun's direction at Ls 0.
    """
    y = mars_orbit_normal()
    p = mars_pole()
    x = p - (p @ y) * y
    x /= np.linalg.norm(x)
    return np.array([x, y, np.cross(x, y)])


def equatorial_to_mars_frame(v: np.ndarray) -> np.ndarray:
    """A J2000 equatorial direction (or N x 3 array of them) in the explorer's frame, normalised."""
    v = np.asarray(v, dtype=float)
    norm = np.linalg.norm(v, axis=-1, keepdims=True)
    if np.any(norm == 0):
        raise ValueError("direction vectors must be non-zero")
    return (v / norm) @ mars_frame().T


def sun_direction(ls_deg: float) -> np.ndarray:
    """Direction from Mars to the Sun at areocentric longitude Ls, in the explorer's frame."""
    ls = np.radians(ls_deg)
    return np.array([np.sin(ls), 0.0, np.cos(ls)])


MARS_OBLIQUITY_TODAY = float(np.degrees(np.arccos(mars_pole() @ mars_orbit_normal())))
