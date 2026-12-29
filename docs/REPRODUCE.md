# Reproduce every result

All commands run from the repository root after

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pytest tests/ -v        # about 2 minutes
ruff check .
```

Times are for 4 CPU cores. Every script prints what it wrote, and `--help` lists its options.

| Step | Command | Writes | Time |
| --- | --- | --- | --- |
| Surface temperatures, any latitude and dust | `python scripts/surface_temperature.py --lat 0 40 --dust none typical storm` | a table (and `--csv`) | 1 min |
| Ice table and freeze–thaw, pole to pole | see block 1 | `data/results/freeze_thaw_grid.npz` (C&B 2007 humidity), `freeze_thaw_grid_wet.npz` (sensitivity), `freeze_thaw_buried_0p02m.npz` | 3 × 17-40 min |
| Validation table | `python scripts/validate_model.py` | `docs/VALIDATION.md` | seconds |
| Last 20 Myr | `python scripts/follow_history.py` (downloads La2004 once) | `freeze_thaw_history.csv`, `freeze_thaw_bands.json` | seconds |
| Elevation grid | `pip install -e ".[dem]" && python scripts/fetch_mola.py` | `mola_elevation_0p5deg.npz` | 1 min |
| Ice table by elevation | `python scripts/run_ice_elevation.py --from-grid data/results/freeze_thaw_grid.npz` (or `--workers 4` to run the model) | `ice_table_elevation.npz`; add `--humidity wet --from-grid data/results/freeze_thaw_grid_wet.npz --out data/results/ice_table_elevation_wet.npz` for the sensitivity case | seconds (30 min) |
| Dust scenarios | see block 2 | `data/results/dust/*.npz` | 70 min |
| Surface melting vs Richardson & Mischna (2005) | `python scripts/compare_surface_melting.py` | `data/results/surface_melting_rm2005.json` → `docs/VALIDATION.md` | 2 min |
| Ice limit by obliquity vs Chamberlain & Boynton (2007) | `python scripts/compare_ice_boundary.py` | `data/results/ice_boundary_literature.json` → `docs/VALIDATION.md` | 1 s |
| Freeze-thaw depth to 40 m | `python scripts/freezing_depth.py` | `data/results/freezing_depth.json` → `docs/VALIDATION.md` | 2.5 min |
| Dust comparison | `python scripts/compare_dust.py` | `docs/DUST.md`, `docs/figures/dust_*.png` | seconds |
| Stars for the site | `python scripts/build_sky.py` (downloads two ESL files) | `web/public/data/sky.json` | seconds |
| Globe relief (normal map) | `pip install -e ".[dem]" Pillow && python scripts/make_normal_map.py` | `web/public/textures/mars_normal.jpg` | 20 s |
| Globe colour | `pip install -e ".[dem]" Pillow && python scripts/fetch_viking_color.py` (reads ~640 MB) | `web/public/textures/mars_color.jpg` | 1 min |

**Block 1: the pole-to-pole grid**

```bash
OBL="15 17.5 20 22.5 25.19 27.5 30 32.5 35 37.5 40 42.5 45"
python scripts/run_freeze_thaw.py --out data/results/freeze_thaw_grid.npz \
    --obliquities $OBL --lat-min -89 --lat-max 89 --workers 4
# sensitivity case: the earlier, wetter water table
python scripts/run_freeze_thaw.py --out data/results/freeze_thaw_grid_wet.npz --humidity wet \
    --obliquities $OBL --lat-min -89 --lat-max 89 --workers 4
python scripts/run_freeze_thaw.py --out data/results/freeze_thaw_buried_0p02m.npz --buried-depth 0.02 \
    --obliquities $OBL --lat-min -89 --lat-max 89 --workers 4
```

The committed files drop the `daily_max_ice` array to stay small; a re-run has it.

**Block 2: dust scenarios** (2° latitude, obliquity 25 to 40°, both perihelion seasons)

```bash
for d in clear typical dusty storm; do
  python scripts/run_freeze_thaw.py --out data/results/dust/ice_$d.npz --dust $d \
      --lat-step 2 --lat-min -88 --lat-max 88 --obliquities 25 30 35 40 --years 3 --workers 4
  python scripts/run_freeze_thaw.py --out data/results/dust/buried_0p02m_$d.npz --buried-depth 0.02 --dust $d \
      --lat-step 2 --lat-min -88 --lat-max 88 --obliquities 25 30 35 40 --years 3 --workers 4
done
```

Your own scenario: replace `--dust $d` by `--tau 2.0` (any optical depth from 0 to 10). Surface type:
`--surfaces nominal dusty rocky` runs the three thermal-inertia/albedo pairs side by side.

## Data sources

| Data | Source | Licence / terms | In the repo |
| --- | --- | --- | --- |
| La2004 Mars orbital solution | IMCCE, `INSOLN.LA2004.MARS.ASC` (`marsclimate.history.LASKAR_URL`) | free for research, cite Laskar et al. 2004 | no, downloaded on first use into `data/laskar/` |
| HRSC–MOLA blended DEM | USGS Astrogeology (`scripts/fetch_mola.py`) | public domain (US government) | yes, binned to 0.5° |
| Viking MDIM 2.1 colour mosaic | USGS Astrogeology (`scripts/fetch_viking_color.py`) | public domain (US government) | yes, as a 4096 × 2048 JPEG |
| Model grids | this repository | MIT, with the code | yes |
| Stars and constellation figures | XHIP (Anderson & Francis 2012) via d3-celestial (O. Frohn), as packaged in the Exoplanet Science Lab's `public/sky/` | BSD 3-Clause, (c) 2015 Olaf Frohn | yes, stars to V = 6 in `web/public/data/sky.json` |
