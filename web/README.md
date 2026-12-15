# Website: Explore, Analyze, Methods (web)

A Vite + React + three.js site that puts the model on a 3D Mars globe, with the brain terrain detections
from [Mars-Brain-Coral-Network](https://github.com/pearsonkyle/Mars-Brain-Coral-Network).

- Pick an obliquity (15–45°) and a perihelion season, or press play to run the last 20 Myr
  (Laskar et al. 2004); the globe tilts to match.
- Blue: ice within 1 m that stays below 250 K. Orange to dark red: shallow ice that warms past 250 K
  (or 273 K with the threshold switch), shaded by freeze–thaw cycles per Mars year.
- Globe shading can instead show 20 Myr totals that include elevation: freeze–thaw cycles, water held as
  pore ice in the top metre, and where pressure exceeds the triple point.
- Dashed rings: the brain terrain bands. Green: confirmed detections; yellow: candidates (smaller and paler
  under 0.5% of the image segmented).

## Pages

* `#/` Explore: the globe (`src/App.tsx`, `Globe.tsx`, `Timeline.tsx`, `Profile.tsx`).
* `#/analyze`: the model in the browser (`src/pages/Analyze.tsx`), run in a Web Worker. `src/model/` is a
  line-by-line port of `src/marsclimate/` (orbit, dust, thermal, ice); `src/model/model.test.ts` checks it against
  `src/model/reference.json`, written by `python scripts/make_web_reference.py`. Re-run that script after changing
  either model.
* `#/methods/<tab>`: Methods, Data sources, Validation (reads `public/data/validation.json`, written by
  `python scripts/validate_model.py`), Reproduce, References, How to cite (`src/pages/Methods.tsx`).

## Run

```bash
cd web
npm ci
npm run dev        # http://localhost:5173
npm test           # unit tests for src/data.ts
npm run build      # static site in web/dist (relative paths, host anywhere)
```

The GitHub Pages workflow (`.github/workflows/pages.yml`) builds this folder on every push to `main`.

## Where the data come from

`public/data/*.json` are generated, not edited:

| File | Made by | From |
| --- | --- | --- |
| `ice.json` | Mars-Brain-Coral-Network `scripts/export_web_data.py` | this repo's `data/results/freeze_thaw_grid.npz` and `freeze_thaw_buried_0p02m.npz` |
| `history.json` | Mars-Brain-Coral-Network `scripts/export_history.py` | the same grids and the Laskar 2004 solution |
| `maps.json` | Mars-Brain-Coral-Network `scripts/export_spots.py` | `ice_table_elevation.npz`, `mola_elevation_0p5deg.npz` |
| `detections.json`, `rocks.json` | Mars-Brain-Coral-Network `scripts/export_web_data.py` | that repo's detection catalogue and rock statistics |

The exporters still live in Mars-Brain-Coral-Network because the detections do; the model grids they read
are the ones committed here. Moving the three model exporters into this repo is on the list in `HANDOFF.md`.

## Screenshots and video

With the site served (`npm run build && npx vite preview --port 4173`):

```bash
node scripts/capture.cjs globes /tmp/globe                   # globe panels: 4 tilts x 2 perihelion seasons
node scripts/capture.cjs movie /tmp/frames 50                # whole 20 Myr, one frame per 50 kyr
ffmpeg -framerate 24 -i /tmp/frames/%05d.jpg -c:v libx264 -pix_fmt yuv420p -crf 20 explorer.mp4
```
