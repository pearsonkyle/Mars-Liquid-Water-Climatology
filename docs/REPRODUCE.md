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
| Brain terrain sites: albedo and thermal inertia | `pip install -e ".[dem]" && python scripts/fetch_site_thermal.py data/sites/brain_terrain_images.csv --out data/sites/brain_terrain_sites.csv` (TES maps and THEMIS windows from ASU's map server) | `data/sites/brain_terrain_sites.csv` | 10 min |
| The model at those sites | `python scripts/run_sites.py data/sites/brain_terrain_sites.csv --out data/results/sites_brain_terrain.csv`, and the same on `brain_terrain_sites_uniform.csv` (albedo 0.25, TI 250) into `sites_brain_terrain_uniform.csv`, then `python scripts/summarize_sites.py` | `data/results/sites_brain_terrain*.csv` → `docs/SITES.md` | 2 × 10 min |
| Brain terrain against the rest of its image | `python scripts/terrain_thermal.py data/sites/brain_terrain_sites.csv --masks ../Mars-Brain-Coral-Network/output` (fetches each image's PDS label and thumbnail from hirise-pds and a THEMIS window from ms-mars.mars.asu.edu, cached in `data/thermal_maps/hirise/`) | `data/results/terrain_ti_inside_outside.csv` | 10 min |
| Buried-ice signature | `python scripts/ice_signature.py` | `data/results/ice_signature.json` | 1 min |
| Night temperatures through the year | `python scripts/themis_seasons.py data/sites/brain_terrain_sites.csv --masks ../Mars-Brain-Coral-Network/output` (ODE search at oderest.rsl.wustl.edu, THEMIS IRPBT rows from static.mars.asu.edu by range request, cached in `data/thermal_maps/themis/`), then `python scripts/season_signature.py` | `data/results/themis_seasons.csv`, `season_signature.json` | 25 min, then 10 min |
| Day images (for inertia vs emissivity) | `python scripts/themis_seasons.py data/sites/brain_terrain_sites.csv --masks ../Mars-Brain-Coral-Network/output --day` | `data/results/themis_days.csv` | 30 min |
| THEMIS calibration of the model | `python scripts/themis_calibration.py` (night images against the model at each site; writes the night-fit inertia per site and the sites file with it), then `python scripts/run_sites.py data/sites/brain_terrain_sites_nightfit.csv --out data/results/sites_brain_terrain_nightfit.csv` | `data/results/themis_calibration.json`, `site_ti_from_nights.csv`, `data/sites/brain_terrain_sites_nightfit.csv`, `sites_brain_terrain_nightfit.csv` | 5 min, then 5 min |
| Registration of mask and THEMIS | `python scripts/themis_registration.py` (reads the cached THEMIS rows) | `data/results/themis_registration.json` | 15 min |
| Neighbouring HiRISE images with no brain terrain | `python scripts/neighbour_images.py --statevector ../Mars-Brain-Coral-Network/output/statevector.json` (labels and THEMIS windows cached in `data/thermal_maps/hirise/`) | `data/results/neighbour_images.csv`, `neighbour_images.json` | 3 min |
| Inertia, emissivity or albedo | `python scripts/surface_contrast_fit.py` | `data/results/surface_contrast_fit.json` | 1 min |
| Candidates north and south | `python scripts/export_candidates.py --statevector ../Mars-Brain-Coral-Network/output/statevector.json --masks ../Mars-Brain-Coral-Network/output`, then `python scripts/terrain_thermal.py data/sites/candidate_sites_midlat.csv --masks ../Mars-Brain-Coral-Network/output --out data/results/terrain_ti_candidates.csv` | `data/sites/candidate_sites*.csv`, `data/results/terrain_ti_candidates.csv` | seconds, then 2 h |
| Candidates through the year (night images, north and south) | `python scripts/themis_seasons.py data/sites/candidate_sites_midlat.csv --masks ../Mars-Brain-Coral-Network/output --out data/results/themis_seasons_candidates.csv` (may be split into shards and the CSVs joined), then `python scripts/season_signature.py --seasons data/results/themis_seasons_candidates.csv --terrain data/results/terrain_ti_candidates.csv --strength data/sites/candidate_sites.csv --per-place --out data/results/season_signature_candidates.json` (one value per place) | `data/results/themis_seasons_candidates.csv`, `season_signature_candidates.json` | about 3 h in 4 shards, then 1 min |
| Control sites for the thermal maps | `python scripts/thermal_controls.py --dundas ../Mars-Brain-Coral-Network/story/data/dundas2021` (landing sites and polar ice from `data/sites/thermal_controls_published.csv`, Dundas et al. 2021 Tables S1 and S4; the same TES maps and THEMIS windows as `fetch_site_thermal.py`), then `python scripts/summarize_sites.py` | `data/results/thermal_controls.csv`, `thermal_controls.json` | 10 min |
| Per-site THEMIS overlays (story popup) | `python scripts/site_overlays.py --masks ../Mars-Brain-Coral-Network/output` (not committed: 57 MB) | `data/results/overlays/` | 1 min |
| Water and ice proxies around the images | `python scripts/regional_water.py data/sites/brain_terrain_sites.csv --statevector ../Mars-Brain-Coral-Network/output/statevector.json` (maps cached in `data/thermal_maps/`) | `data/results/regional_water_sites.csv`, `regional_water_summary.json` | 40 min first run, then seconds |
| Per-site contrast table for the story hub | `python scripts/export_site_contrast.py` | `data/results/site_contrast.csv` | seconds |
| Crater ages for the timeline | `python scripts/export_ages.py` (`--extra table.csv` adds ages in the same columns plus a `source` column) | `data/reference/morgan2025_table1.csv` → `web/public/data/ages.json` | seconds |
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
| TES albedo (Christensen et al. 2001) | USGS Astrogeology mosaic, 7.4 km | public domain (US government) | no, sampled values in `data/sites/` |
| TES thermal inertia (Putzig & Mellon 2007); THEMIS quantitative thermal inertia 100 m | ASU JMARS map server (`ms-mars.mars.asu.edu`) | cite the papers; ASU's terms | no, sampled values in `data/sites/` |
| Model grids | this repository | MIT, with the code | yes |
| Stars and constellation figures | XHIP (Anderson & Francis 2012) via d3-celestial (O. Frohn), as packaged in the Exoplanet Science Lab's `public/sky/` | BSD 3-Clause, (c) 2015 Olaf Frohn | yes, stars to V = 6 in `web/public/data/sky.json` |
