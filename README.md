# Mars Liquid Water Climatology

An open model of where Mars has had shallow ground ice warm enough to freeze and thaw, and when.
It runs a 1D thermal model of the ground for any latitude, obliquity, perihelion season, surface,
elevation and dust load, finds the equilibrium ice table, counts freeze–thaw crossings, and follows
the results through the last 20 million years of Mars's orbit (Laskar et al. 2004).

It was built to test why the brain terrain of Mars sits at 35–44° latitude
([Mars-Brain-Coral-Network](https://github.com/pearsonkyle/Mars-Brain-Coral-Network)), but nothing here
depends on that project: give it any latitude band.

**[Open the 3D explorer](https://pearsonkyle.github.io/Mars-Liquid-Water-Climatology/)**: a Mars globe that
replays the last 20 Myr of axial tilt and shows where shallow ice freezes and thaws, with the brain terrain
detections on top. It runs in the browser; the source is in [`web/`](web/README.md).

![The explorer 5.6 Myr ago, at 46.9° tilt: shallow ice warming past 250 K reaches from the pole to the brain terrain bands](docs/figures/explorer_history.jpg)

| Freeze–thaw cycles over 20 Myr, with elevation | Water held as pore ice in the top metre |
| --- | --- |
| ![Freeze-thaw cycles over 20 Myr](docs/figures/explorer_cycles.jpg) | ![Pore-ice water in the top metre](docs/figures/explorer_water.jpg) |

![The Orbit view 5.6 Myr ago: Mars's orbit with perihelion in northern summer, the seasons, Earth's orbit for scale and the real stars behind](docs/figures/explorer_orbit.jpg)

The Orbit view shows Mars moving around the Sun by Kepler's law for the climate shown, against the real stars
(placed with Mars's own pole; checked in `tests/test_frames.py`). Green dots are confirmed brain terrain detections, yellow dots candidates, and dashed rings the brain
terrain bands ([Mars-Brain-Coral-Network](https://github.com/pearsonkyle/Mars-Brain-Coral-Network)).

The site has three tabs:

* **Explore**: the globe and the 20 Myr timeline.
* **Analyze**: runs the thermal and ice model in your browser for any latitude, elevation, tilt, perihelion,
  surface and dust load. It shows temperature with depth and through the year, the ice-table depth and the
  freeze–thaw crossings, with a CSV download and the matching Python command. The browser model is a port of
  the Python package and matches it to 10⁻⁶ K (`web/src/model/model.test.ts`).
* **Methods**: how every number, layer and map is calculated (equation, code, check), plus data sources,
  validation, reproduction steps, references and how to cite.

| Analyze | Methods |
| --- | --- |
| ![Analyze page](docs/figures/analyze.jpg) | ![Methods page](docs/figures/methods.jpg) |

![Freeze-thaw over the last 20 and 5 Myr by latitude](docs/figures/history.png)

*Share of time with ice within 1 m that passes 250 K at 2 cm depth (top), and the number of such
crossings (bottom), by latitude. `python scripts/follow_history.py && python scripts/plot_history.py`.*

## What it finds (nominal surface: thermal inertia 250, albedo 0.25, clear sky)

* Over the last 20 Myr, shallow ice that passes 250 K begins at 35–36° latitude in both hemispheres
  and never occurs equatorward of 34°. Most brain terrain detections begin at the same latitudes.
* Averaged over the northern brain terrain band (33.7–45.4°N) that is about 45 million crossings in
  20 Myr, but only 0.5 million in the last 5 Myr: since about 4 Myr ago the obliquity has stayed too low.
  The southern band (29.8–49.1°S) gets about 43 million and 0.4 million.
* Ice never reaches 273 K at 2 cm on this surface at any obliquity from 15° to 45°. 250 K stands for the
  range where thin films and brines can be mobile.
* Elevation moves the ice table by tens of centimetres (40°N, 35° obliquity: 0.45 m at −8 km, 0.72 m at
  0 km, 1.0 m at +6 km) and so the water held in the top metre, but not where freeze–thaw happens.
* Dust (τ 0.1 to 3) warms the mean surface and pushes the ice margin poleward (at 35° obliquity from
  about 37° to 48°), and where shallow ice remains it crosses 250 K more often. Nothing reaches 273 K.
  Details: [docs/DUST.md](docs/DUST.md).

Every number has its check in [docs/VALIDATION.md](docs/VALIDATION.md): four of six published ice-table
benchmarks are matched, and the two misses are explained there.

## Run it

```bash
git clone https://github.com/pearsonkyle/Mars-Liquid-Water-Climatology
cd Mars-Liquid-Water-Climatology
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pytest tests/ -v
```

Surface temperatures in a minute:

```bash
python scripts/surface_temperature.py --lat 0 22 40 --dust none clear typical dusty storm
python scripts/surface_temperature.py --lat 40 --obliquity 35 --perihelion 71 --tau 2.5
```

Freeze–thaw through the last 20 Myr for your own latitude band and threshold:

```bash
python scripts/follow_history.py --threshold 250 --band mybox 30 50 --tag mybox
```

A new grid with your own dust load (any τ from 0 to 10) or surface:

```bash
python scripts/run_freeze_thaw.py --tau 1.5 --surfaces nominal rocky --lat-step 2 --workers 4 \
    --out data/results/my_grid.npz
```

In Python:

```python
import numpy as np
from marsclimate.dust import Dust
from marsclimate.orbit import Orbit
from marsclimate.thermal import Column, run_model

orbit = Orbit(obliquity=35.0, eccentricity=0.0934, ls_perihelion=71.0)
run = run_model(orbit, Column(latitude_deg=np.array([40.0]), dust=Dust(tau=1.0)), years=3)
print(run.surface_min, run.surface_mean, run.surface_max)
```

[docs/REPRODUCE.md](docs/REPRODUCE.md) regenerates every file in `data/results/`, with run times.

## Documentation

| | |
| --- | --- |
| [docs/METHODS.md](docs/METHODS.md) | every equation, with the module it is in |
| [docs/VALIDATION.md](docs/VALIDATION.md) | comparison with published results, the dust solver's exact limits, and what is not validated |
| [docs/DUST.md](docs/DUST.md) | ice margin and freeze–thaw for clear, typical, dusty and storm skies |
| [docs/SITES.md](docs/SITES.md) | measured albedo and thermal inertia at the brain terrain images, and the model run with them |
| [docs/REFERENCES.md](docs/REFERENCES.md) | what each paper is used for, with BibTeX |
| [docs/REPRODUCE.md](docs/REPRODUCE.md) | commands, run times and data sources |
| [web/README.md](web/README.md) | the 3D explorer: run it, where its data come from, screenshots and video |

## Package layout

| Module | What it does |
| --- | --- |
| `marsclimate.orbit` | orbit and sunlight for any obliquity, eccentricity and perihelion |
| `marsclimate.dust` | delta-Eddington sunlight through dust, and the dust's thermal glow |
| `marsclimate.thermal` | implicit 1D heat conduction with CO2 frost, an ice-cemented layer and dust |
| `marsclimate.ice` | vapour pressure, equilibrium ice table, crossing counts |
| `marsclimate.history` | Laskar 2004 history, grid blending, per-latitude and per-band totals |
| `marsclimate.elevation`, `marsclimate.spots` | pressure from elevation, ground-ice water maps |
| `marsclimate.scenarios` | ice-margin and freeze–thaw edges for comparing runs |
| `marsclimate.validation` | the published benchmarks |
| `marsclimate.epochs` | arcsine weighting over an obliquity cycle (quick estimates without the history) |

## Limits

Flat ground; one albedo, thermal inertia and dust load per run, constant through the year; one global
water column per obliquity (an assumed table, the model's largest uncertainty); the 20 Myr history blends a
model grid instead of re-running at every step. [docs/METHODS.md](docs/METHODS.md) lists all of them.

## Cite

See [CITATION.cff](CITATION.cff), and cite the papers in [docs/REFERENCES.md](docs/REFERENCES.md) for the
parts you use.

## Licence

MIT ([LICENSE](LICENSE)). The La2004 solution is downloaded from IMCCE and not redistributed here.
