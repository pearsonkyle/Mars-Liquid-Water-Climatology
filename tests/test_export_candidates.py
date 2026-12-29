"""Tests for scripts/export_candidates.py."""
import importlib.util
import sys
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "export_candidates", Path(__file__).resolve().parents[1] / "scripts" / "export_candidates.py"
)
ec = importlib.util.module_from_spec(_spec)
sys.modules["export_candidates"] = ec
_spec.loader.exec_module(ec)


def test_candidates_skip_vetted_and_maskless() -> None:
    flagged = {"ESP_1_RED": {"lat": 40, "lon": -10, "segmentation_percent": 0.7},
               "ESP_2_RED": {"lat": 41, "lon": 10, "segmentation_percent": 0.1},
               "ESP_3_RED": {"lat": 42, "lon": 10, "segmentation_percent": 0.01},
               "ESP_4_RED": {"lat": 43, "lon": 10}}
    rows = ec.candidate_rows(flagged, vetted={"ESP_2"}, has_mask=lambda n: n != "ESP_4")
    assert [r["name"] for r in rows] == ["ESP_1", "ESP_3"]
    assert rows[0]["strength"] == "strong" and rows[0]["lon"] == "350.0000"
    assert rows[1]["strength"] == "faint"


def test_latitude_band_takes_both_hemispheres() -> None:
    rows = [{"lat": "24.9"}, {"lat": "25.0"}, {"lat": "-40"}, {"lat": "60.0"}, {"lat": "-60.1"}]
    assert [r["lat"] for r in ec.latitude_band(rows, 25, 60)] == ["25.0", "-40", "60.0"]
