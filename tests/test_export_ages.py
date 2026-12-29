"""Tests for scripts/export_ages.py: surface ages for the explorer's timeline."""
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("export_ages", ROOT / "scripts" / "export_ages.py")
export_ages = importlib.util.module_from_spec(_spec)
sys.modules["export_ages"] = export_ages
_spec.loader.exec_module(export_ages)


def test_reads_morgan_table1_as_published() -> None:
    rows = export_ages.read_table(ROOT / "data/reference/morgan2025_table1.csv")
    assert len(rows) == 22
    first = rows[0]
    # Morgan et al. (2025) Table 1, Ismenius Lacus CCF, fresh craters, first fit: 3.3 +/- 0.9 Ma from 14 craters
    assert (first["region"], first["landform"], first["population"]) == ("Ismenius Lacus", "CCF", "fresh")
    assert first["age_ma"] == 3.3 and first["err_ma"] == 0.9 and first["n"] == 14
    assert all(r["source"] == export_ages.MORGAN for r in rows)
    fresh = sorted(r["age_ma"] for r in rows if r["population"] == "fresh" and r["fit"] == 1)
    assert fresh == [2.58, 2.9, 3.3, 4.6]  # the youngest surface ages, 2.6-4.6 Ma


def test_rejects_bad_rows(tmp_path: Path) -> None:
    p = tmp_path / "t.csv"
    head = "region,landform,area_km2,population,fit,age_ma,err_ma,d_min_m,d_max_m,n\n"
    p.write_text(head + "A,CCF,10,fresh,1,-3,1,50,100,5\n")
    with pytest.raises(SystemExit, match="age"):
        export_ages.read_table(p)
    p.write_text(head + "A,CCF,10,fresh,1,3,1,50,100\n")
    with pytest.raises(SystemExit, match="columns"):
        export_ages.read_table(p)
