# Methods

Every equation below is in the code named beside it, and every module has a test in `tests/`.
Numbers quoted here come from files in `data/results/` that the commands in
[REPRODUCE.md](REPRODUCE.md) regenerate.

## 1. Orbit and sunlight (`marsclimate.orbit`)

For obliquity ε, eccentricity e and solar longitude of perihelion Ls_p, time is converted to Ls through
Kepler's equation. The solar declination is sin δ = sin ε sin Ls. The flux at the top of the atmosphere is
S(Ls) = 1361 W m⁻² / r², with r in AU, r = a(1 − e²) / (1 + e cos(Ls − Ls_p)) and a = 1.52366 AU. The cosine of
the solar zenith angle is μ = sin φ sin δ + cos φ cos δ cos h (latitude φ, hour angle h), set to zero at night.

## 2. Subsurface heat conduction (`marsclimate.thermal`)

A column of regolith on a grid that stretches geometrically from 2 mm to 12 m is integrated with
backward Euler: ρc ∂T/∂t = ∂/∂z (k ∂T/∂z), with zero flux at the bottom. Conductivity follows from
thermal inertia, k = I² / ρc (ρc = 1.2 × 10⁶ J m⁻³ K⁻¹ for dry regolith and 2.0 × 10⁶ for ice-cemented
regolith, whose inertia is 2000). Below the ice table the column switches to the ice-cemented values.

The surface energy balance is

    ε σ T⁴ = F_sun + F_IR,gas + F_dust − G

where G is the conducted flux. The T⁴ term is linearised about the previous step. Without dust,
F_sun = (1 − A) S μ and F_IR,gas = 0.04 S μ_noon (Schorghofer & Aharonson 2005). When the surface would
fall below the CO2 frost point (147 K) it is held there and the frost mass grows by the energy deficit
over the latent heat (5.9 × 10⁵ J kg⁻¹); the frost albedo is 0.6. Statistics are taken in the last
simulated Mars year, after `years − 1` years of spin-up.

## 3. Dust (`marsclimate.dust`)

**Sunlight.** One well-mixed dust layer of visible optical depth τ, single-scattering albedo ϖ = 0.92 and
asymmetry g = 0.68 (Wolff et al. 2009) sits over a Lambertian surface of albedo A. The delta-Eddington
scaling (Joseph, Wiscombe & Weinman 1976) gives τ' = (1 − ϖg²)τ, ϖ' = (1 − g²)ϖ / (1 − ϖg²),
g' = g / (1 + g). The two diffuse fluxes obey the Eddington two-stream equations with the γ coefficients of
Meador & Weaver (1980); they are solved as a boundary-value problem on a fine grid in optical depth
(400 layers), with the direct beam S μ exp(−τ'/μ) as the source and the surface reflecting both direct and
diffuse light. The result is three fractions of the incoming sunlight: absorbed by the ground, absorbed by
the dust and reflected to space. They are tabulated in μ and albedo (`SunlightTable`) and interpolated at
every time step.

**Thermal glow.** Dust holds little heat, so what it absorbs is re-emitted at once, half of it down:

    F_dust = ½ ⟨S μ a_dust⟩_sol + ½ ε_dust ⟨ε σ T_s⁴⟩_sol,   ε_dust = 1 − exp(−1.66 r τ)

where ⟨⟩_sol is the mean over the last sol, a_dust is the dust-absorbed fraction, r = τ_IR / τ_vis
(`ir_ratio`, 0.25 by default) and 1.66 the diffusivity factor. This one-layer grey atmosphere with no heat
capacity is what makes dusty nights warmer and dusty days cooler. Named scenarios: clear (τ = 0.1),
typical (0.5), dusty (1.0), storm (3.0); any τ from 0 to 10 can be given with `--tau`.

## 4. Ground ice (`marsclimate.ice`)

Saturation vapour pressure over ice is Murphy & Koop (2005). The near-surface water partial pressure is
p_v = W × 10⁻⁶ ρ_w g (M_CO2 / M_H2O) for a well-mixed column W (precipitable microns). W follows
Chamberlain & Boynton (2007, Table 2), log-linearly between their values: 0.33 pr-µm at 15°, 4 at 20°,
14.1 at today's 25.19° (their present-orbit case, inside the observed 10-20 pr-µm of Smith 2002), 100 at
30°, 128 at 35°, 110 at 40° and 94 at 45°. It peaks at 35° because the polar caps that supply the vapour
shrink at higher tilt. This table is the model's largest assumption. The earlier, wetter table (2, 15, 128
and 600 pr-µm at 15°, 25°, 35° and 45°) is kept as `--humidity wet`; it made ice stable at every latitude
at 40-45° tilt, which no published model finds ([VALIDATION.md](VALIDATION.md)).

The **equilibrium ice table** is the shallowest depth at which the annual-mean saturation vapour density of
the dry column falls to the atmosphere's, ρ_atm = p_v / (R_v T̄_s) (Schorghofer & Aharonson 2005). A second
run places ice-cemented ground at that depth and records the temperature there.

A **freeze–thaw cycle** is one warming crossing of a threshold (250 K or 273 K) by ice 2 cm below the
surface, counted in a third run that places ice at 2 cm. Cycles are counted only where the equilibrium ice
table is within 1 m. 273 K is the melting point of pure ice; 250 K stands for the range where thin films of
unfrozen water and brines can be mobile. The nominal surface never reaches 273 K at the ice.

## 5. Elevation (`marsclimate.elevation`, `marsclimate.spots`)

Surface pressure is P = 610 Pa × exp(−h / 11.1 km). Water vapour is taken as well mixed near the ground,
so ρ_atm scales with P; the ice table is recomputed for elevations −8 to +12 km in 1 km steps
(`scripts/run_ice_elevation.py`). Water held as pore ice in the top metre is φ ρ_ice max(0, 1 − z) with
porosity φ = 0.4. Where P exceeds the triple point (611.657 Pa) liquid water is not forbidden by pressure.
The elevation grid is the USGS HRSC–MOLA blend binned to 0.5° (`scripts/fetch_mola.py`).

## 6. Obliquity history (`marsclimate.history`)

The Laskar et al. (2004) La2004 solution gives e, ε and the longitude of perihelion ϖ̄ every 1 kyr;
Ls_p = ϖ̄ + 180°. The model is run on a grid of obliquities for two perihelion seasons, Ls 251 (today,
southern summer) and Ls 71 (northern summer). At each step the grid is interpolated linearly in obliquity
and the two seasons are blended with weight

    w_north = ½ + ½ cos(Ls_p − 71°) × e / 0.0934

This is an approximation to re-running the model at every step; it has not been compared with a full
re-run (see [VALIDATION.md](VALIDATION.md)). One kyr is 531.7 Mars years.

## 7. Simplifications

Flat ground with no slopes or shadowing; one albedo and thermal inertia per run; dust constant through the
year; one global water column per obliquity (this is why the Phoenix ice depth is too deep, see
VALIDATION.md); no latent heat at the ice table; no vapour diffusion in time (the ice table is in
equilibrium at every step).
