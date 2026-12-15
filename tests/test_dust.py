"""Tests for marsclimate.dust: two-stream sunlight through dust, checked in its exact limits."""
import numpy as np
import pytest

from marsclimate.dust import DUST_SCENARIOS, Dust, SunlightTable, two_stream


@pytest.mark.parametrize("albedo", [0.0, 0.25])
def test_clear_sky_limit(albedo: float) -> None:
    out = two_stream(tau=0.0, ssa=0.92, g=0.68, mu0=0.6, surface_albedo=albedo)
    assert out["surface"] == pytest.approx(1 - albedo, abs=1e-9)
    assert out["atmosphere"] == pytest.approx(0.0, abs=1e-9)
    assert out["reflected"] == pytest.approx(albedo, abs=1e-9)


@pytest.mark.parametrize("mu0", [0.2, 0.5, 1.0])
def test_pure_absorber_is_beer_lambert(mu0: float) -> None:
    # Over a black surface no diffuse light exists, so the result is exact.
    out = two_stream(tau=0.8, ssa=0.0, g=0.0, mu0=mu0, surface_albedo=0.0)
    assert out["surface"] == pytest.approx(np.exp(-0.8 / mu0), rel=1e-6)
    # Over a bright surface the Eddington closure sends a little reflected light back down
    # even without scattering, a known limitation; it stays within a few percent.
    out = two_stream(tau=0.8, ssa=0.0, g=0.0, mu0=mu0, surface_albedo=0.3)
    assert out["surface"] == pytest.approx(0.7 * np.exp(-0.8 / mu0), rel=0.05)


@pytest.mark.parametrize("tau", [0.3, 1.0, 4.0])
def test_conservative_scattering_conserves_energy(tau: float) -> None:
    out = two_stream(tau=tau, ssa=1.0, g=0.68, mu0=0.7, surface_albedo=0.2)
    assert out["atmosphere"] == pytest.approx(0.0, abs=2e-3)
    assert out["surface"] + out["reflected"] == pytest.approx(1.0, abs=2e-3)


def test_budget_closes_and_dust_dims_the_ground() -> None:
    prev = 1.0
    for tau in (0.1, 0.5, 1.0, 2.0, 5.0):
        out = two_stream(tau=tau, ssa=0.92, g=0.68, mu0=0.8, surface_albedo=0.25)
        assert out["surface"] + out["atmosphere"] + out["reflected"] == pytest.approx(1.0, abs=1e-9)
        assert 0 < out["surface"] < prev
        prev = out["surface"]


def test_forward_scattering_keeps_most_light_at_moderate_dust() -> None:
    # Strongly forward-scattering dust passes much more light than the direct beam alone.
    out = two_stream(tau=1.0, ssa=0.92, g=0.68, mu0=1.0, surface_albedo=0.25)
    assert out["surface"] / 0.75 > 2 * np.exp(-1.0)


def test_table_interpolates_two_stream() -> None:
    dust = Dust(tau=1.0)
    table = SunlightTable(dust, albedos=np.array([0.25, 0.6]))
    mu = np.array([0.0, 0.35, 0.9])
    got = table.surface(mu, np.array([0.25, 0.25, 0.6]))
    assert got[0] == 0.0
    exact = two_stream(1.0, dust.ssa, dust.g, 0.35, 0.25)["surface"]
    assert got[1] == pytest.approx(exact, rel=0.02)
    with pytest.raises(ValueError):
        table.surface(mu, np.array([0.25, 0.3, 0.6]))


def test_scenarios_and_validation() -> None:
    assert set(DUST_SCENARIOS) == {"clear", "typical", "dusty", "storm"}
    assert DUST_SCENARIOS["clear"].tau < DUST_SCENARIOS["storm"].tau
    with pytest.raises(ValueError):
        Dust(tau=-1.0)
    with pytest.raises(ValueError):
        Dust(tau=1.0, ssa=1.5)
