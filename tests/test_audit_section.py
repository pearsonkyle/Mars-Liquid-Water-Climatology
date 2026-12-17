"""Tests for scripts/audit_section.py (the statistics it quotes)."""
import importlib.util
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
