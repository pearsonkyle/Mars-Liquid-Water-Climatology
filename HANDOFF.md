# Handoff

State as of 2026-12-29 (version 0.5.0).

## What exists
- The website in `web/` (Explore, Analyze, Methods), deployed to GitHub Pages by `.github/workflows/pages.yml` from `main`.
  Analyze runs a TypeScript port of the model, tested against the Python model.
- The model (`src/marsclimate/`), ported from Mars-Brain-Coral-Network's `climate/` with a new dust module.
- Committed grids: pole-to-pole ice table and ice-at-2-cm runs (13 obliquities, two perihelion seasons),
  ice table by elevation, 0.5° elevation grid, and four dust scenarios at 2° and obliquity 25–40°
  (`daily_max_ice` stripped to keep them small).
- `scripts/follow_history.py` gives 39 M and 43 M crossings in 20 Myr for the north and south bands (all
  detections). Versions up to 0.3.3 (and Mars-Brain-Coral-Network's `climate/` port) gave 45 M and 43 M: its deep
  ground was not spun up, which left high latitudes up to 13 K too warm at 12 m and the ice table up to 23%
  too deep. 0.4.0 shifts the column to the surface's annual mean after each spin-up year and is checked
  against Schorghofer's MSIM (docs/VALIDATION.md); the grids were rebuilt.
- 0.5.0 joins that spin-up fix with main's Chamberlain & Boynton (2007) water vapour (PR 10); every grid, the
  dust runs, the history, the site runs, VALIDATION.md, SITES.md and the web reference were rebuilt with both.
  The band totals depend on the spin-up, not on the humidity. The explorer's `ice.json`, `maps.json` and
  `history.json` are exported in Mars-Brain-Coral-Network (`scripts/export_web_data.py`, `export_spots.py`,
  `export_history.py`) from these grids and copied here.

## Not done yet
- Nominal atmosphere: no attenuation of sunlight. MSIM's standard (Kieffer-style) atmosphere is 5 K colder
  and puts ice about half as deep (docs/VALIDATION.md); compare both with TES/THEMIS surface temperatures.
- Site properties are in `data/sites/brain_terrain_sites.csv` (TES albedo, TES and THEMIS thermal inertia at
  287 vetted images; `scripts/fetch_site_thermal.py`) and the model at those sites in docs/SITES.md
  (`scripts/run_sites.py`). Still to do: add them as Analyze surface presets and to Methods "Data sources";
  the masks are now used
  for thermal inertia (brain terrain 4.5% below the rest of its image; `scripts/terrain_thermal.py`), and
  `scripts/ice_signature.py` shows one inertia map cannot tell ice 5-10 cm down from a finer surface;
  THEMIS night temperatures through the year (`scripts/themis_seasons.py`, `season_signature.py`, 544 images)
  fit a finer surface (chi2 6 / 4) and reject ice 2-10 cm down under brain terrain alone (chi2 99-164). A
  finer surface over ice 15 cm or deeper is not excluded; fitting combinations is the next step.
- THEMIS audit (docs/SITES.md, "Audit of the THEMIS comparison"): the model is about 10 K warmer than THEMIS at
  night with the mosaic's inertia (`scripts/themis_calibration.py`); the night-fit inertia is 0.63 of the mosaic's
  and makes ice within 1 m far more common. Find the cause first (the nominal atmosphere above is a candidate:
  MSIM's is 5 K colder). Day + night contrasts (`surface_contrast_fit.py`) fit lower inertia alone and bound a
  12.6 um emissivity difference to under 0.24% (2 sigma). The far ring (2-6 km) does not enlarge the contrast;
  the cold is tied to the patches at the 1-2 km scale (`themis_registration.py`). Per-site overlays for the
  story popup: `scripts/site_overlays.py`.
- Latitude- and season-dependent humidity (Mars Climate Database), which would fix the Phoenix depth miss.
- Dust that varies with season; comparison of the dust glow with a GCM or with measured storm temperatures.
- Slopes (pole- and equator-facing).
- Re-running the model at every history step to check the grid blend.
- Move the explorer's three model exporters (`ice.json`, `history.json`, `maps.json`) from Mars-Brain-Coral-Network
  into `scripts/` here, reading the band edges as arguments.
- Dust scenarios in the explorer.
