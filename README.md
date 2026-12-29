# Muscle Hypertrophy Meta-Research

[![DOI](https://img.shields.io/badge/SportRxiv-10.51224%2FSportRxiv.1240-blue)](https://doi.org/10.51224/SportRxiv.1240)

Secondary meta-analysis of hypertrophy variability across weekly set volume (Pelland et al., 2026) and proximity to failure (Robinson et al., 2024).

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

## Repository Structure
- [`docs/manuscript.md`](docs/manuscript.md) / [`docs/manuscript.pdf`](docs/manuscript.pdf) — Preprint text and PDF.
- [`docs/supplementary_methods.md`](docs/supplementary_methods.md) — Supplementary Methods (per-study stratification, `delta.sd` audit, coherent-**S** and R cross-check scope).
- [`docs/protocol.md`](docs/protocol.md) — Initial analysis plan.
- `scripts/` — Data fetch (`fetch_data.py`), primary analysis (`run_analysis.py`), sensitivity checks (`additional_checks.py`), R cross-check (`crosscheck_r.R`), tests (`verify_stats.py`), and figures (`make_figures.py`).
- `results/` — Model outputs (`summary.json`, `additional_checks.json`, `r_crosscheck.json`), figures (`figures/`), contrast tables, and Supplementary Table S1 ([`table_s1_study_characteristics.csv`](results/tables/table_s1_study_characteristics.csv)).
- `data/raw/` — Raw OSF spreadsheets from Pelland et al. ([`osf.io/6z3xu`](https://osf.io/6z3xu/)) and Robinson et al. ([`osf.io/7knsj`](https://osf.io/7knsj/)); not committed, fetch with `scripts/fetch_data.py`.

## Quick Run
```bash
# 1. Fetch raw OSF datasets
python3 scripts/fetch_data.py

# 2. Run analyses, R cross-check, and tests
uv run --python 3.12 --with pandas --with openpyxl --with numpy --with scipy python scripts/run_analysis.py
uv run --python 3.12 --with pandas --with openpyxl --with numpy --with scipy python scripts/additional_checks.py
Rscript scripts/crosscheck_r.R
uv run --python 3.12 --with pandas --with openpyxl --with numpy --with scipy python scripts/verify_stats.py

# 3. Regenerate figures and PDF
uv run --python 3.12 --with pandas --with numpy --with matplotlib python scripts/make_figures.py
python3 scripts/build_pdf.py
```
