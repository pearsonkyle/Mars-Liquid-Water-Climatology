"""Tests for the readers in scripts/fetch_site_thermal.py (no network)."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "fetch_site_thermal", Path(__file__).resolve().parents[1] / "scripts" / "fetch_site_thermal.py"
)
fst = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fst)


def _vicar(arr: np.ndarray, fmt: str, dtype: str) -> bytes:
    nl, ns = arr.shape
    label = f"LBLSIZE=200 FORMAT='{fmt}' TYPE='IMAGE' ORG='BSQ' NL={nl} NS={ns} NB=1 INTFMT='LOW' REALFMT='RIEEE'"
    return label.ljust(200).encode("latin1") + arr.astype(dtype).tobytes()


def test_parse_vicar_half_and_real() -> None:
    a = np.arange(12).reshape(3, 4)
    np.testing.assert_array_equal(fst.parse_vicar(_vicar(a, "HALF", "<i2")), a)
    b = np.linspace(-1.5, 900.25, 6).reshape(2, 3)
    np.testing.assert_allclose(fst.parse_vicar(_vicar(b, "REAL", "<f4")), b, rtol=1e-6)
    with pytest.raises(ValueError):
        fst.parse_vicar(b"not vicar")
    with pytest.raises(ValueError, match="truncated"):
        fst.parse_vicar(_vicar(a, "HALF", "<i2")[:-4])


def test_tes_at_reads_the_right_cell_and_skips_no_data() -> None:
    grid = np.zeros((3600, 7200))
    grid[999:1002, 600:603] = 200.0  # 40.0 N, 30.0 E at 20 pixels a degree
    grid[1000, 601] = 0.0  # no data in the centre is skipped
    assert fst.tes_at(grid, 40.0 - 0.025, 30.025) == 200.0
    assert np.isnan(fst.tes_at(grid, -40.0, 30.0))


def test_ring_medians_separate_centre_and_ring() -> None:
    n = 178
    yy, xx = np.mgrid[0:n, 0:n] - (n - 1) / 2.0
    r_px = np.hypot(yy, xx)
    km = 2 * fst.WINDOW_DEG * fst.MARS_KM_PER_DEG / n
    window = np.where(r_px * km <= 3.0, 300.0, 150.0)  # at the equator, km is the same both ways
    centre, ring = fst.ring_medians(window, 0.0)
    assert centre == 300.0 and ring == 150.0


def test_get_retries_a_cut_off_answer(monkeypatch: pytest.MonkeyPatch) -> None:
    import http.client

    calls = {"n": 0}

    class Resp:
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def read(self) -> bytes:
            calls["n"] += 1
            if calls["n"] == 1:
                raise http.client.IncompleteRead(b"x", 10)
            return b"ok"

    monkeypatch.setattr(fst.urllib.request, "urlopen", lambda url, timeout: Resp())
    monkeypatch.setattr(fst.time, "sleep", lambda s: None)
    assert fst._get("https://example.invalid/x") == b"ok"
    assert calls["n"] == 2
