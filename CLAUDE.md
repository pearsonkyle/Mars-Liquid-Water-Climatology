# Mars Liquid Water Climatology

Python package `marsclimate` (src layout) plus scripts that regenerate everything in `data/results/` and `docs/`.

## Commands
- `pip install -e ".[dev]"` · `pytest tests/ -v` · `ruff check .`
- Model runs and their times: `docs/REPRODUCE.md`. Long runs take `--workers N`.

## Rules for this repo
- `src/marsclimate/` is science code: numpy only, no plotting, no network. Plotting and downloads live in `scripts/`.
- Every new model or option gets a test against an independent reference (an analytic limit, a published
  value, another code) before results are built on it. Write the test first.
- Report numbers with their check. If something could not be run or compared, say so in `docs/VALIDATION.md`
  ("Not validated"). README stays short.
- Generated docs (`docs/VALIDATION.md`, `docs/DUST.md`, figures) are written by scripts; change the script, not the file.
- Version lives in both `pyproject.toml` and `src/marsclimate/__init__.py`; bump them together (semver).
- Validate user input in scripts (ranges for latitude, obliquity, τ, depths) and fail with a clear message.
