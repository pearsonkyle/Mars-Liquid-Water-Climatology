"""Summaries for comparing model runs (dust loads, surfaces): where ice and freeze-thaw begin."""
from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from marsclimate.history import MIN_CYCLES_PER_YEAR, SHALLOW_ICE_M
from marsclimate.validation import ice_edge


def edges(lat: NDArray[np.float64], z_ice: NDArray[np.float64], cycles: NDArray[np.float64],
          shallow: float = SHALLOW_ICE_M) -> dict[str, float]:
    """Most equatorward latitude, per hemisphere, with ice within ``shallow`` m, and with such
    ice also crossing the threshold at least MIN_CYCLES_PER_YEAR times a year (NaN if none)."""
    lat = np.asarray(lat, dtype=float)
    z = np.asarray(z_ice, dtype=float)
    thawing = np.where(np.asarray(cycles) >= MIN_CYCLES_PER_YEAR, z, np.nan)
    return {
        "ice_north": ice_edge(z, lat, True, shallow),
        "ice_south": ice_edge(z, lat, False, shallow),
        "thaw_north": ice_edge(thawing, lat, True, shallow),
        "thaw_south": ice_edge(thawing, lat, False, shallow),
    }
