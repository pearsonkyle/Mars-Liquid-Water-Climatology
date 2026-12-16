"""Tests for marsclimate.thermal."""
import numpy as np
import pytest

from marsclimate.orbit import Orbit
from marsclimate.thermal import Column, make_grid, run_model, solve_tridiagonal


def test_solve_tridiagonal_matches_dense() -> None:
    rng = np.random.default_rng(0)
    n, m = 6, 3
    a = rng.uniform(-1, 0, (n, m))
    c = rng.uniform(-1, 0, (n, m))
    b = 3 + rng.uniform(0, 1, (n, m))
    d = rng.uniform(0, 1, (n, m))
    x = solve_tridiagonal(a, b, c, d)
    for j in range(m):
        mat = np.diag(b[:, j]) + np.diag(a[1:, j], -1) + np.diag(c[:-1, j], 1)
        np.testing.assert_allclose(mat @ x[:, j], d[:, j], rtol=1e-10)


def test_grid_is_increasing() -> None:
    z = make_grid(n=30, z_top=0.002, z_bottom=10.0)
    assert z[0] == pytest.approx(0.002)
    assert z[-1] == pytest.approx(10.0, rel=1e-6)
    assert np.all(np.diff(z) > 0)


def test_equator_temperatures_are_martian() -> None:
    orb = Orbit(obliquity=25.19, eccentricity=0.0934, ls_perihelion=251.0)
    col = Column(latitude_deg=np.array([0.0]), albedo=0.25, thermal_inertia=250.0)
    res = run_model(orb, col, years=2, steps_per_sol=48)
    ts = res.surface_max
    assert 270 < ts[0] < 310  # equatorial daytime maxima
    assert 150 < res.surface_min[0] < 200
    assert 200 < res.surface_mean[0] < 230


def test_polar_night_holds_co2_frost_temperature() -> None:
    orb = Orbit(obliquity=25.19, eccentricity=0.0934, ls_perihelion=251.0)
    col = Column(latitude_deg=np.array([80.0]), albedo=0.25, thermal_inertia=250.0)
    res = run_model(orb, col, years=2, steps_per_sol=24)
    assert res.surface_min[0] == pytest.approx(col.t_co2, abs=1.0)


def test_per_column_surface_properties() -> None:
    orb = Orbit(obliquity=25.19, eccentricity=0.0934, ls_perihelion=251.0)
    col = Column(latitude_deg=np.array([0.0, 0.0]), albedo=np.array([0.28, 0.18]),
                 thermal_inertia=np.array([100.0, 400.0]))
    res = run_model(orb, col, years=1, steps_per_sol=24)
    # dusty, low-inertia ground swings more over a sol than rocky ground
    assert res.surface_max[0] - res.surface_min[0] > res.surface_max[1] - res.surface_min[1]


def test_column_rejects_bad_inertia() -> None:
    with pytest.raises(ValueError):
        Column(latitude_deg=np.array([0.0, 10.0]), thermal_inertia=np.array([100.0, -1.0]))
    with pytest.raises(ValueError):
        Column(latitude_deg=np.array([0.0, 10.0]), thermal_inertia=np.array([100.0, 200.0, 300.0]))


def test_dust_dims_days_and_warms_nights() -> None:
    from marsclimate.dust import Dust

    orbit = Orbit(obliquity=25.19)
    lat = np.array([0.0, 40.0])
    clear = run_model(orbit, Column(latitude_deg=lat), years=1, steps_per_sol=24)
    none = run_model(orbit, Column(latitude_deg=lat, dust=Dust(tau=0.0)), years=1, steps_per_sol=24)
    np.testing.assert_allclose(none.surface_max, clear.surface_max)
    storm = run_model(orbit, Column(latitude_deg=lat, dust=Dust(tau=3.0)), years=1, steps_per_sol=24)
    assert np.all(storm.surface_max < clear.surface_max - 10)
    assert np.all(storm.surface_min[:1] > clear.surface_min[:1])


# Reference: Schorghofer's MSIM solvers (conductionQ/conductionT, generalorbit; github.com/nschorgh/MSIM)
# driven with the same physics as run_model (no attenuation, 4% IR of noon sunlight, emissivity 0.95,
# CO2 frost at 147 K with albedo 0.6, rho*c 1.2e6, 12 m column), run until the bottom temperature
# changes by less than 1e-4 K a year (121-184 Mars years). Present orbit, TI 250, albedo 0.25.
# Columns: latitude, annual-mean surface T, bottom T (K), equilibrium ice depth (m) for p_v 0.1411 Pa.
MSIM_REFERENCE = [
    (55.0, 193.672, 193.681, 0.9746),
    (60.0, 186.121, 186.125, 0.5750),
    (68.0, 176.074, 176.069, 0.3331),
    (-60.0, 180.103, 180.075, 0.5637),
]


def test_deep_ground_is_spun_up_like_msim() -> None:
    """After a few years the deep ground must sit at the long-run mean, not at the starting guess."""
    from marsclimate.ice import R_VAPOR, equilibrium_ice_depth

    lat = np.array([r[0] for r in MSIM_REFERENCE])
    res = run_model(Orbit(25.19, 0.0934, 251.0), Column(latitude_deg=lat), years=4, steps_per_sol=48)
    p_v = 0.14111366860984328
    for j, (_, ts_ref, tb_ref, z_ref) in enumerate(MSIM_REFERENCE):
        assert res.surface_mean[j] == pytest.approx(ts_ref, abs=0.5)
        assert res.t_mean[-1, j] == pytest.approx(tb_ref, abs=0.5)
        z = equilibrium_ice_depth(res.depth, res.rho_sat_mean[:, j], p_v / (R_VAPOR * res.surface_mean[j]))
        # backward Euler on 40 nodes puts the ice 1-12% deeper than MSIM (80 nodes, Crank-Nicolson);
        # 80 nodes and 96 steps a sol halve that
        assert z == pytest.approx(z_ref, rel=0.15)


def test_surface_series_agrees_with_the_statistics() -> None:
    orbit = Orbit(obliquity=25.19)
    res = run_model(orbit, Column(latitude_deg=[0.0, 40.0]), years=2, steps_per_sol=24, record_surface=True)
    s = res.surface_series
    assert s is not None and s.shape[1] == 2
    np.testing.assert_allclose(s.mean(axis=0), res.surface_mean, rtol=1e-12)
    np.testing.assert_allclose(s.min(axis=0), res.surface_min)
    np.testing.assert_allclose(s.max(axis=0), res.surface_max)
    assert run_model(orbit, Column(latitude_deg=[0.0]), years=1, steps_per_sol=24).surface_series is None
