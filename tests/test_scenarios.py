import numpy as np

from marsclimate.scenarios import edges


def test_edges_find_ice_margin_and_freeze_thaw_onset() -> None:
    lat = np.array([-60.0, -40.0, -20.0, 0.0, 20.0, 40.0, 60.0])
    z = np.array([0.1, 0.8, np.nan, np.nan, 2.0, 0.6, 0.1])
    cyc = np.array([5.0, 0.0, 9.0, 9.0, 9.0, 3.0, 1.0])  # 20N is warm but its ice is deeper than 1 m
    out = edges(lat, z, cyc)
    assert out == {"ice_north": 40.0, "ice_south": -40.0, "thaw_north": 40.0, "thaw_south": -60.0}


def test_edges_nan_when_nothing_qualifies() -> None:
    lat = np.array([-10.0, 10.0])
    out = edges(lat, np.array([np.nan, 3.0]), np.array([4.0, 4.0]))
    assert all(np.isnan(v) for v in out.values())
