"""Sunlight through a dusty atmosphere and the dust's thermal glow.

Solar flux at the ground uses the delta-Eddington two-stream approximation (Joseph, Wiscombe &
Weinman 1976; coefficients of Meador & Weaver 1980) for one well-mixed dust layer over a
Lambertian surface. The two flux equations are solved as a boundary-value problem on a fine grid
in optical depth, which stays exact in the clear-sky, pure-absorber and conservative limits
(tests/test_dust.py).

Dust that absorbs sunlight re-emits it in the thermal infrared. Because dust and air hold little
heat, we take half of the sol-averaged absorbed sunlight as extra down-welling infrared, and half
of the surface emission the dust absorbs (thermal opacity = ir_ratio * visible opacity, diffusivity
factor 1.66) as further down-welling infrared: a one-layer grey atmosphere with no heat
capacity. These two terms are what make dusty nights warmer.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

DIFFUSIVITY = 1.66


@dataclass(frozen=True)
class Dust:
    """Column dust properties (broadband solar); ssa and g are typical of Martian dust (Wolff et al. 2009)."""

    tau: float  # visible column optical depth, normalised to the local surface pressure
    ssa: float = 0.92  # single-scattering albedo
    g: float = 0.68  # asymmetry parameter
    # Broadband thermal-infrared to visible optical depth. The 9 um band alone is about 0.5 of the
    # visible; averaged over the thermal spectrum dust is more transparent, so we take 0.25. This is a
    # tunable choice, not a fit (docs/VALIDATION.md).
    ir_ratio: float = 0.25

    def __post_init__(self) -> None:
        if not np.isfinite(self.tau) or self.tau < 0:
            raise ValueError("tau must be >= 0")
        if not 0 <= self.ssa <= 1:
            raise ValueError("ssa must be within [0, 1]")
        if not -1 < self.g < 1:
            raise ValueError("g must be within (-1, 1)")
        if self.ir_ratio < 0:
            raise ValueError("ir_ratio must be >= 0")

    @property
    def ir_emissivity(self) -> float:
        """Share of upward thermal emission the dust absorbs."""
        return float(1.0 - np.exp(-DIFFUSIVITY * self.ir_ratio * self.tau))


#: Named scenarios. "typical" is a non-storm background; "storm" a global dust event.
DUST_SCENARIOS: dict[str, Dust] = {
    "clear": Dust(tau=0.1),
    "typical": Dust(tau=0.5),
    "dusty": Dust(tau=1.0),
    "storm": Dust(tau=3.0),
}


def two_stream(tau: float, ssa: float, g: float, mu0: float, surface_albedo: float,
               n: int = 400) -> dict[str, float]:
    """Fractions of the incident solar flux (F0 * mu0) absorbed by the surface, by the dust, and reflected."""
    if mu0 <= 0:
        return {"surface": 0.0, "atmosphere": 0.0, "reflected": 0.0}
    if tau <= 0:
        return {"surface": 1.0 - surface_albedo, "atmosphere": 0.0, "reflected": surface_albedo}
    # delta scaling of the forward peak
    f = g * g
    tau_s = (1 - ssa * f) * tau
    w = (1 - f) * ssa / (1 - ssa * f)
    gs = g / (1 + g)
    g1 = (7 - w * (4 + 3 * gs)) / 4
    g2 = -(1 - w * (4 - 3 * gs)) / 4
    g3 = (2 - 3 * gs * mu0) / 4
    g4 = 1 - g3
    # unknowns: up[0..n], dn[0..n] on a uniform grid; trapezoid rule between nodes
    t = np.linspace(0.0, tau_s, n + 1)
    h = t[1] - t[0]
    src = w * np.exp(-t / mu0)  # direct beam scattered per unit optical depth (incident beam = mu0)
    size = 2 * (n + 1)
    a = np.zeros((size, size))
    b = np.zeros(size)
    up = lambda i: i  # noqa: E731
    dn = lambda i: n + 1 + i  # noqa: E731
    row = 0
    for i in range(n):
        s = 0.5 * (src[i] + src[i + 1])
        # dF_up/dt = g1 F_up - g2 F_dn - g3 S
        a[row, up(i + 1)] += 1 - 0.5 * h * g1
        a[row, up(i)] += -1 - 0.5 * h * g1
        a[row, dn(i + 1)] += 0.5 * h * g2
        a[row, dn(i)] += 0.5 * h * g2
        b[row] = -h * g3 * s
        row += 1
        # dF_dn/dt = g2 F_up - g1 F_dn + g4 S
        a[row, dn(i + 1)] += 1 + 0.5 * h * g1
        a[row, dn(i)] += -1 + 0.5 * h * g1
        a[row, up(i + 1)] += -0.5 * h * g2
        a[row, up(i)] += -0.5 * h * g2
        b[row] = h * g4 * s
        row += 1
    direct_bottom = mu0 * np.exp(-tau_s / mu0)
    a[row, dn(0)] = 1.0  # no diffuse light enters at the top
    row += 1
    a[row, up(n)] = 1.0  # surface reflects what reaches it
    a[row, dn(n)] = -surface_albedo
    b[row] = surface_albedo * direct_bottom
    sol = np.linalg.solve(a, b)
    down_bottom = sol[dn(n)] + direct_bottom
    surface = (1 - surface_albedo) * down_bottom / mu0
    reflected = sol[up(0)] / mu0
    return {"surface": float(surface), "atmosphere": float(1.0 - surface - reflected), "reflected": float(reflected)}


class SunlightTable:
    """Two-stream results tabulated in mu0 for a few surface albedos, for fast lookup in a time loop."""

    def __init__(self, dust: Dust, albedos: NDArray[np.float64], n_mu: int = 41) -> None:
        self.dust = dust
        self.albedos = np.unique(np.asarray(albedos, dtype=float))
        self.mu = np.linspace(0.0, 1.0, n_mu)
        shape = (self.albedos.size, n_mu)
        self._surface = np.zeros(shape)
        self._atmos = np.zeros(shape)
        for i, alb in enumerate(self.albedos):
            for j, m in enumerate(self.mu):
                r = two_stream(dust.tau, dust.ssa, dust.g, float(m), float(alb), n=120)
                self._surface[i, j], self._atmos[i, j] = r["surface"], r["atmosphere"]

    def _index(self, albedo: NDArray[np.float64]) -> NDArray[np.int64]:
        idx = np.searchsorted(self.albedos, albedo)
        idx = np.clip(idx, 0, self.albedos.size - 1)
        if not np.allclose(self.albedos[idx], albedo):
            raise ValueError("albedo not in table")
        return idx

    def _lookup(self, table: NDArray[np.float64], mu: NDArray[np.float64], albedo: NDArray[np.float64]):
        mu = np.clip(np.asarray(mu, dtype=float), 0.0, 1.0)
        idx = self._index(np.asarray(albedo, dtype=float))
        x = mu * (self.mu.size - 1)
        j = np.minimum(x.astype(int), self.mu.size - 2)
        f = x - j
        return table[idx, j] * (1 - f) + table[idx, j + 1] * f

    def surface(self, mu: NDArray[np.float64], albedo: NDArray[np.float64]) -> NDArray[np.float64]:
        """Share of F0 * mu absorbed by the surface."""
        return self._lookup(self._surface, mu, albedo)

    def atmosphere(self, mu: NDArray[np.float64], albedo: NDArray[np.float64]) -> NDArray[np.float64]:
        """Share of F0 * mu absorbed by the dust."""
        return self._lookup(self._atmos, mu, albedo)
