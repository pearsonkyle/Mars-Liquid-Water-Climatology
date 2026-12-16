"""Tests for scripts/export_site_contrast.py."""
import importlib.util
import sys
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "export_site_contrast", Path(__file__).resolve().parents[1] / "scripts" / "export_site_contrast.py"
)
esc = importlib.util.module_from_spec(_spec)
sys.modules["export_site_contrast"] = esc
_spec.loader.exec_module(esc)


def test_long_table() -> None:
    terrain = [{"name": "ESP_1", "lat": "40", "lon": "10", "vetting": "yes", "ti_brain": "190.0",
                "ti_other": "200.0", "ti_random": "nan"}]
    regional = [{"name": "ESP_1", "lat": "40", "lon": "10", "vetting": "yes", "swim_ci_0_1m": "0.3",
                 "swim_ci_0_1m_ring": "0.2", "weh_mons": "6.1", "weh_mons_ring": "9"}]
    rows = esc.contrast_rows(terrain, regional)
    assert [r["factor"] for r in rows] == ["themis_ti", "swim_ci_0_1m", "weh_mons"]
    assert rows[0]["inside"] == "190.0" and rows[0]["random"] == ""
    assert rows[1]["around"] == "0.2"
    assert rows[2]["around"] == ""  # neutron footprint is far larger than any ring
    assert set(rows[0]) == set(esc.COLUMNS)
