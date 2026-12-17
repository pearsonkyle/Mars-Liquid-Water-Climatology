"""Tests for scripts/audit_section.py (the statistics it quotes)."""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "audit_section", Path(__file__).resolve().parents[1] / "scripts" / "audit_section.py"
)
au = importlib.util.module_from_spec(_spec)
sys.modules["audit_section"] = au
_spec.loader.exec_module(au)


def test_paired_median_share_and_wilcoxon() -> None:
    """Against scipy's Wilcoxon on the same differences; rows with a missing value are left out."""
    from scipy import stats

    rng = np.random.default_rng(3)
    a, b = rng.normal(0, 1, 40), rng.normal(0.5, 1, 40)
    rows = [{"a": f"{x}", "b": f"{y}"} for x, y in zip(a, b, strict=True)]
    rows += [{"a": "", "b": "1"}, {"a": "nan", "b": "2"}]
    r = au.paired(rows, "a", "b")
    assert r["n"] == 40
    assert r["median"] == pytest.approx(np.median(a - b))
    assert r["below"] == pytest.approx(np.mean(a - b < 0))
    assert r["p"] == pytest.approx(stats.wilcoxon(a - b).pvalue)


def test_paired_too_few_rows() -> None:
    assert np.isnan(au.paired([{"a": "1", "b": "2"}], "a", "b")["median"])


def test_candidate_season_lines(tmp_path: Path) -> None:
    g = {"time": "dawn", "ls": [90, 180], "n": 48, "median": -0.56, "interval_68": [-0.66, -0.31],
         "templates": {"fine": -0.53, "ice_0.05": 7.0, "ice_0.1": 5.7, "ice_0.3": 3.2}}
    e = {"n_images": 167, "n_sites": 70, "median_difference": -0.48, "groups": [g],
         "group_chi2": {"fine": {"chi2": 10.2, "dof": 4}, "ice_0.3": {"chi2": 13.1, "dof": 4}}}
    p = tmp_path / "s.json"
    p.write_text(json.dumps({"surface": {"south": {"base_ti": 282, "fine_fraction": 0.034}},
                             "hemispheres": {"south": {"candidate strong": e}}}))
    text = "\n".join(au.candidate_season_lines(p))
    assert "| south | before dawn | 90-180 | 48 | -0.56" in text
    assert "3.2 K warmer before dawn" in text and "48 images show them 0.56 K colder" in text
