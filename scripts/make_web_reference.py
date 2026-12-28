"""Write web/src/model/reference.json: Python model results the browser port must reproduce.

The TypeScript model in web/src/model/ is a line-by-line port; web/src/model/model.test.ts compares it
with these numbers. Re-run after changing either side:  python scripts/make_web_reference.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marsclimate.dust import Dust, two_stream  # noqa: E402
from marsclimate.ice import (  # noqa: E402
    DEFAULT_HUMIDITY,
    HUMIDITY_TABLES,
    R_VAPOR,
    atmospheric_vapor_pressure,
    equilibrium_ice_depth,
    water_column_for_obliquity,
)
from marsclimate.orbit import Orbit  # noqa: E402
from marsclimate.thermal import Column, run_model  # noqa: E402

YEARS, STEPS = 2, 24
CASES = [
    {"name": "equator today", "lat": 0.0, "obl": 25.19, "lsp": 251.0, "albedo": 0.25, "ti": 250.0, "tau": 0.0},
    {"name": "40N tilt 35 northern-summer perihelion", "lat": 40.0, "obl": 35.0, "lsp": 71.0, "albedo": 0.25,
     "ti": 250.0, "tau": 0.0},
    {"name": "40N dusty", "lat": 40.0, "obl": 35.0, "lsp": 71.0, "albedo": 0.25, "ti": 250.0, "tau": 1.0},
    {"name": "60S rocky", "lat": -60.0, "obl": 25.19, "lsp": 251.0, "albedo": 0.18, "ti": 400.0, "tau": 0.0},
]


def run(case: dict) -> dict:
    orbit = Orbit(obliquity=case["obl"], eccentricity=0.0934, ls_perihelion=case["lsp"])
    dust = Dust(tau=case["tau"]) if case["tau"] > 0 else None
    kw = {"latitude_deg": np.array([case["lat"]]), "albedo": case["albedo"], "thermal_inertia": case["ti"],
          "dust": dust}
    dry = run_model(orbit, Column(**kw), years=YEARS, steps_per_sol=STEPS)
    rho_atm = atmospheric_vapor_pressure(water_column_for_obliquity(case["obl"])) / (R_VAPOR * dry.surface_mean[0])
    z_eq = equilibrium_ice_depth(dry.depth, dry.rho_sat_mean[:, 0], rho_atm)
    ice = np.array([0.02])
    buried = run_model(orbit, Column(**kw, ice_depth=ice), years=YEARS, steps_per_sol=STEPS, probe_depth=ice)
    return {
        **case,
        "surface_min": float(dry.surface_min[0]), "surface_mean": float(dry.surface_mean[0]),
        "surface_max": float(dry.surface_max[0]),
        "t_max_depth": [float(v) for v in dry.t_max[:, 0]], "t_mean_depth": [float(v) for v in dry.t_mean[:, 0]],
        "z_ice": None if np.isnan(z_eq) else float(z_eq),
        "buried_cycles": [float(v) for v in buried.probe["cycles"][:, 0]],
        "buried_tmax": float(buried.probe["daily_max"].max()),
    }


def main() -> None:
    splits = [{"tau": t, "mu0": m, "albedo": a, **two_stream(t, 0.92, 0.68, m, a, n=120)}
              for t in (0.5, 3.0) for m in (0.2, 0.8) for a in (0.25, 0.6)]
    humidity = {k: {"obl": o.tolist(), "column": c.tolist()} for k, (o, c) in HUMIDITY_TABLES.items()}
    out = {"years": YEARS, "steps_per_sol": STEPS, "cases": [run(c) for c in CASES], "two_stream": splits,
           "humidity": humidity, "default_humidity": DEFAULT_HUMIDITY}
    path = ROOT / "web" / "src" / "model" / "reference.json"
    path.write_text(json.dumps(out, indent=1))
    print("wrote", path)


if __name__ == "__main__":
    main()
