# Muscle Hypertrophy Meta-Research

Reproducible statistical re-analysis and meta-research on open resistance-training hypertrophy datasets.

## Workspace Layout
- [`docs/project_notes.md`](docs/project_notes.md) — Lean project notes, dataset audit summary, and current status.
- [`docs/protocol.md`](docs/protocol.md) — Locked pre-analysis preregistration protocol (`lnVR`/`lnCVR` dose-dependent variability).
- [`docs/results_summary.md`](docs/results_summary.md) — Lean results summary and hypothesis scorecard (H1–H4).
- [`scripts/run_analysis.py`](scripts/run_analysis.py) — Reproducible CHE/REML + CRVE meta-analysis pipeline (`results/summary.json`, `results/tables/`).
- [`scripts/make_figures.py`](scripts/make_figures.py) — Generates 4 publication-grade figures in `results/figures/`.
- `data/raw/pelland_volume/` — Verbatim OSF files from Pelland et al. ([`osf.io/6z3xu`](https://osf.io/6z3xu/)).
- `data/raw/robinson_ptf/` — Verbatim OSF files from Robinson et al. ([`osf.io/7knsj`](https://osf.io/7knsj/)).
- [`scripts/inspect_datasets.py`](scripts/inspect_datasets.py) — Audits schemas, raw pre/post completeness, designs, and exposure ranges.

## Quick Run
```bash
# 1. Fetch raw OSF datasets (gitignored due to unspecified OSF licenses)
python3 scripts/fetch_data.py

# 2. Run statistical analysis & regenerate figures
uv run --offline --python 3.12 --with pandas --with openpyxl --with numpy --with scipy --with statsmodels --with matplotlib python scripts/run_analysis.py
uv run --offline --python 3.12 --with pandas --with numpy --with matplotlib python scripts/make_figures.py
```
