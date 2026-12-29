"""Tests for scripts/run_sites.py: a site with the grid's surface reproduces the committed grids."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("run_sites", ROOT / "scripts" / "run_sites.py")
run_sites = importlib.util.module_from_spec(_spec)
sys.modules["run_sites"] = run_sites  # dataclasses look their module up
_spec.loader.exec_module(run_sites)


def _write(tmp_path: Path, rows: list[str]) -> Path:
    p = tmp_path / "sites.csv"
    p.write_text("name,lat,lon,albedo,thermal_inertia,elevation_m\n" + "\n".join(rows) + "\n")
    return p


def test_sites_reproduce_the_grids(tmp_path: Path) -> None:
    """Same surface as the grids (TI 250, albedo 0.25): the ice table equals freeze_thaw_grid.npz at the
    datum and ice_table_elevation.npz at -3 km; the 2 cm crossings equal freeze_thaw_buried_0p02m.npz."""
    sites = run_sites.read_sites(_write(tmp_path, ["datum,55,30,0.25,250,0", "low,55,30,0.25,250,-3000"]))
    res = run_sites.run_sites(sites, obliquity=35.0, ls_perihelion=71.0)
    with np.load(ROOT / "data/results/freeze_thaw_grid.npz") as g, \
            np.load(ROOT / "data/results/ice_table_elevation.npz") as e, \
            np.load(ROOT / "data/results/freeze_thaw_buried_0p02m.npz") as b:
        j = int(np.argmin(np.abs(g["lat"] - 55)))
        o = int(np.argmin(np.abs(g["obliquity"] - 35)))
        k = int(np.argmin(np.abs(e["elevation"] + 3000)))
        assert res["ice_table_m"][0] == pytest.approx(g["z_ice"][1, o, j], rel=1e-6)
        assert res["ice_table_m"][1] == pytest.approx(e["z_ice"][1, o, k, j], rel=1e-6)
        assert res["ice_table_m"][1] < res["ice_table_m"][0]  # more vapour on low ground, shallower ice
        thr = list(b["thresholds"]).index(250.0)
        assert res["cycles_250"][0] == pytest.approx(b["cycles"][1, o, thr, j])


def test_read_sites_rejects_bad_input(tmp_path: Path) -> None:
    with pytest.raises(SystemExit, match="thermal_inertia"):
        run_sites.read_sites(_write(tmp_path, ["a,40,30,0.25,5,0"]))
    with pytest.raises(SystemExit, match="lat"):
        run_sites.read_sites(_write(tmp_path, ["a,95,30,0.25,250,0"]))
    p = tmp_path / "short.csv"
    p.write_text("name,lat,lon\na,40,30\n")
    with pytest.raises(SystemExit, match="missing columns"):
        run_sites.read_sites(p)
