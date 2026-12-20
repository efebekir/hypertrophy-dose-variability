# Muscle Hypertrophy Meta-Research

Reproducible statistical re-analysis and meta-research on open resistance-training hypertrophy datasets.

## Workspace Layout
- [`docs/project_notes.md`](docs/project_notes.md) — Lean project notes, dataset audit summary, and current status.
- [`docs/protocol.md`](docs/protocol.md) — Pre-specified analysis protocol (`lnVR`/`lnCVR` dose-dependent variability).
- [`docs/results_summary.md`](docs/results_summary.md) — Lean results summary and hypothesis scorecard (H1–H4).
- [`docs/manuscript_draft.md`](docs/manuscript_draft.md) / [`docs/manuscript_draft.pdf`](docs/manuscript_draft.pdf) — SportRxiv-ready short manuscript and typeset PDF.
- [`scripts/build_pdf.py`](scripts/build_pdf.py) — Converts `docs/manuscript_draft.md` into a typeset PDF via headless Chrome.
- [`LICENSE`](LICENSE) — MIT (code) and CC-BY 4.0 (text and figures).
- [`scripts/run_analysis.py`](scripts/run_analysis.py) — Reproducible CHE/REML + CRVE meta-analysis pipeline (`results/summary.json`, `results/tables/`).
- [`scripts/reviewer_checks.py`](scripts/reviewer_checks.py) — Additional sensitivity and baseline-balance checks (`results/reviewer_checks.json`).
- [`scripts/crosscheck_r.R`](scripts/crosscheck_r.R) — Independent R cross-check (`metafor::rma.mv` + `clubSandwich::coef_test(vcov="CR2")`).
- [`scripts/verify_stats.py`](scripts/verify_stats.py) — Automated mathematical & Python-vs-R cross-check test suite.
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
