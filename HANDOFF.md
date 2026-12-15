# Handoff

State as of 2026-12-15 (version 0.2.0).

## What exists
- The website in `web/` (Explore, Analyze, Methods), deployed to GitHub Pages by `.github/workflows/pages.yml` from `main`.
  Analyze runs a TypeScript port of the model, tested against the Python model.
- The model (`src/marsclimate/`), ported from Mars-Brain-Coral-Network's `climate/` with a new dust module.
- Committed grids: pole-to-pole ice table and ice-at-2-cm runs (13 obliquities, two perihelion seasons),
  ice table by elevation, 0.5° elevation grid, and four dust scenarios at 2° and obliquity 25–40°
  (`daily_max_ice` stripped to keep them small).
- `scripts/follow_history.py` reproduces the brain coral repo's band totals exactly (45 M and 43 M crossings
  in 20 Myr for the north and south bands, using all detections).

## Not done yet
- THEMIS thermal inertia and albedo at brain terrain sites (another analysis is deriving them): add them as
  Analyze surface presets and to Methods "Data sources".
- Latitude- and season-dependent humidity (Mars Climate Database), which would fix the Phoenix depth miss.
- Dust that varies with season; comparison of the dust glow with a GCM or with measured storm temperatures.
- Slopes (pole- and equator-facing).
- Re-running the model at every history step to check the grid blend.
- Move the explorer's three model exporters (`ice.json`, `history.json`, `maps.json`) from Mars-Brain-Coral-Network
  into `scripts/` here, reading the band edges as arguments.
- Dust scenarios in the explorer.
