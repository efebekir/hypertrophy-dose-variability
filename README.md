# Muscle Hypertrophy Meta-Research

[![DOI](https://img.shields.io/badge/SportRxiv-10.51224%2FSportRxiv.1240-blue)](https://doi.org/10.51224/SportRxiv.1240)

Reproducible statistical re-analysis and meta-research on open resistance-training hypertrophy datasets.

## Preprint & Citation

**APA:**  
Şenkardeş, E. B. (2026). *Weekly Resistance Training Volume Does Not Detectably Widen Hypertrophy Variability, Whereas Proximity-to-Failure Evidence Is Inconclusive: A Secondary Meta-Analysis of Variation Across Two Open Datasets.* SportRχiv. https://doi.org/10.51224/SportRxiv.1240

**BibTeX:**
```bibtex
@article{senkardes2026hypertrophy_variability,
  author  = {{\c{S}}enkarde{\c{s}}, Efe Bekir},
  title   = {Weekly Resistance Training Volume Does Not Detectably Widen Hypertrophy Variability, Whereas Proximity-to-Failure Evidence Is Inconclusive: A Secondary Meta-Analysis of Variation Across Two Open Datasets},
  year    = {2026},
  journal = {SportR{$\chi$}iv},
  doi     = {10.51224/SportRxiv.1240},
  url     = {https://doi.org/10.51224/SportRxiv.1240}
}
```

## Workspace Layout
- [`docs/protocol.md`](docs/protocol.md) — Initial analysis plan (`lnVR`/`lnCVR` dose-dependent variability).
- [`docs/manuscript.md`](docs/manuscript.md) / [`docs/manuscript.pdf`](docs/manuscript.pdf) — SportRxiv-ready short manuscript and typeset PDF.
- [`scripts/build_pdf.py`](scripts/build_pdf.py) — Converts `docs/manuscript.md` into a typeset PDF via headless Chrome.
- [`LICENSE`](LICENSE) — MIT (code) and CC-BY 4.0 (text and figures).
- [`scripts/run_analysis.py`](scripts/run_analysis.py) — Reproducible CHE/REML + CRVE meta-analysis pipeline (`results/summary.json`, `results/tables/`).
- [`scripts/additional_checks.py`](scripts/additional_checks.py) — Additional sensitivity, baseline-balance, Egger, sample-size sweep, and lab-clustering checks (`results/additional_checks.json`).
- [`scripts/crosscheck_r.R`](scripts/crosscheck_r.R) — Independent R cross-check (`metafor::rma.mv` + `clubSandwich::coef_test(vcov="CR2")`) across 15 REML+CR2 models and 2 FE models.
- [`scripts/verify_stats.py`](scripts/verify_stats.py) — Automated mathematical & Python-vs-R cross-check test suite.
- [`scripts/make_figures.py`](scripts/make_figures.py) — Generates 5 publication-grade figures in `results/figures/`.
- `data/raw/pelland_volume/` — Verbatim OSF files from Pelland et al. ([`osf.io/6z3xu`](https://osf.io/6z3xu/)).
- `data/raw/robinson_ptf/` — Verbatim OSF files from Robinson et al. ([`osf.io/7knsj`](https://osf.io/7knsj/)).
- [`scripts/inspect_datasets.py`](scripts/inspect_datasets.py) — Audits schemas, raw pre/post completeness, designs, and exposure ranges.

## Quick Run
```bash
# 1. Fetch raw OSF datasets (gitignored due to unspecified OSF licenses)
python3 scripts/fetch_data.py

# 2. Run primary analysis, additional checks, R cross-check, and unit tests
uv run --python 3.12 --with pandas --with openpyxl --with numpy --with scipy python scripts/run_analysis.py
uv run --python 3.12 --with pandas --with openpyxl --with numpy --with scipy python scripts/additional_checks.py
Rscript scripts/crosscheck_r.R
uv run --python 3.12 --with pandas --with openpyxl --with numpy --with scipy python scripts/verify_stats.py

# 3. Regenerate all 5 figures and build the PDF
uv run --python 3.12 --with pandas --with numpy --with matplotlib python scripts/make_figures.py
python3 scripts/build_pdf.py
```
