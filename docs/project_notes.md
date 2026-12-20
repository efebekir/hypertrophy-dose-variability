# Muscle Hypertrophy Meta-Research — Project Notes

## Goal
Produce a rigorous, preregistered, fully reproducible minor scientific study (suitable for a **SportRxiv** short report / methodological paper) using open peer-reviewed hypertrophy trial datasets from OSF.

---

## Dataset Audit Summary

Both flagship hypertrophy meta-regressions were downloaded verbatim from OSF and audited via [`scripts/inspect_datasets.py`](../scripts/inspect_datasets.py).

| Feature | Pelland et al. (Volume & Frequency) | Robinson et al. (Proximity to Failure / RIR) |
| :--- | :--- | :--- |
| **OSF Repository** | [`osf.io/6z3xu`](https://osf.io/6z3xu/) | [`osf.io/7knsj`](https://osf.io/7knsj/) |
| **Raw Data File** | `data/raw/pelland_volume/Extracted_Data.xlsx` | `data/raw/robinson_ptf/V2.PTF.Data.xlsx` |
| **Hypertrophy Rows** | 220 (out of 710 total) | 140 (out of 383 total) |
| **Unique Studies / Arms** | 37 studies / 83 study-groups | 26 studies / 70 study-groups |
| **Raw `n` + Pre/Post Means + SD/SE** | **210/220 (95.5%)** | **140/140 (100.0%)** |
| **Study Design** | Between: 31 (193 rows); Within: 4 (18); Mixed: 2 (9) | Between: 21 (122 rows); Within: 5 (18) |
| **Training Status** | Trained: 21 studies (123); Untrained: 16 (97) | Trained: 15 studies (78); Untrained: 11 (62) |
| **Outcome Types** | Whole-muscle: 206 rows; Fiber biopsy: 14 rows | Mostly B-mode US & MRI + biopsy fiber CSA |
| **Primary Exposure Range** | `sets.week.fractional`: 0–45 (med 9); `weeks`: 6–32 (med 10) | `avg.rir`: 0–21 (med 3.33); `weeks`: 5–14 (med 8) |
| **Original Metric & Model** | `ROMC` (`lnRR`, primary) + `SMCR` (`g`); Bayesian `brms` with `sqrt(sets + 1)` | `SMCR` (`g`) + `ROMC` (`lnRR`); Frequentist `metafor::rma.mv` + RVE, spline knot at `RIR = 0` |

---

## Key Takeaways from Inspecting the Data & R Scripts

1. **Both datasets are ready for `lnRR` and `lnVR`/`lnCVR`:**
   Near-100% of hypertrophy rows contain raw `n`, `pre.mean`, `post.mean`, `pre.sd`, and `post.sd` (95.5% in Pelland; 100.0% in Robinson). We do *not* need to rely on pre-computed effect sizes.
2. **Important novelty check (what the authors *already* did):**
   Both Pelland et al. and Robinson et al. **already computed both `ROMC` (`lnRR`) and `SMCR` (Hedges' *g*)**. Simply re-running `lnRR` alone would *not* be novel.
3. **What is genuinely untested and high-substance:**
   * **Dose-dependent inter-individual response variability (`lnVR` / `lnCVR`):** Steele et al. (2023) tested trained vs. non-training control variance, but neither Pelland nor Robinson tested whether **higher weekly set volume** or **training closer to failure** actually increases response variability (`lnCVR`). Both datasets have the exact raw pre/post SDs needed to test this across 63 combined studies (360 observations).
   * **Formal Specification-Curve / Multiverse Analysis:** Neither paper systematically crossed all defensible modeling choices—metric (`ROMC` vs. `SMCR`), assumed pre–post $r$ sensitivity, excluding fiber biopsies vs. whole-muscle imaging, excluding within-subject unilateral studies, exposure coding (`fractional` vs. `direct` vs. `all`; functional form linear vs. `sqrt` vs. spline), and training-status stratification—to quantify how fragile or robust the headline dose-response curves really are.
4. **Minor code detail spotted in Pelland's `1.Setup.R` (lines 158–165):**
   In `escalc(measure = "ROMC", m1i = post.mean, m2i = pre.mean, sd1i = pooled.pre.sd, sd2i = post.sd, ...)`, `sd1i` and `sd2i` are swapped relative to `m1i` (`post.mean`) and `m2i` (`pre.mean`). Worth checking in our sensitivity analysis whether correcting it changes any weights or estimates.

---

## Current Status & Locked Scope

* **Step 1 (Audit & Novelty Check — Done, 2026-12-19):** Verified via OpenAlex (all 40 citing works of Steele et al., 2023 + full-text search) and Pelland's `Control.Group.Steele.2023.R` that **no prior meta-analysis or preprint has tested dose-dependent `lnVR`/`lnCVR` across weekly volume or proximity to failure**.
* **Step 2 (Preregistration Protocol — Locked):** Written and locked pre-analysis in [`docs/protocol.md`](protocol.md) (v1.1, including user's H1–H4 domain hypotheses).
* **Step 3 (Analysis, Figures & Verification — Done, 2026-12-20):** Executed [`scripts/run_analysis.py`](../scripts/run_analysis.py), [`scripts/make_figures.py`](../scripts/make_figures.py), [`scripts/reviewer_checks.py`](../scripts/reviewer_checks.py), and [`scripts/verify_stats.py`](../scripts/verify_stats.py) (4/4 tests passed). Full findings in [`docs/results_summary.md`](results_summary.md) and `results/figures/`.
* **Step 4 (Revision 2 Manuscript & PDF — Done, 2026-12-20):** Upgraded statistical engine to Bell–McCaffrey CR2 + Satterthwaite *df*, non-redundant common-reference contrasts with exact shared-reference covariance, τ / *I*² / 95% prediction intervals, implied SD_IR bounds, direct change-score lnVR_Δ, uncoupled Egger test, and fixed mean–variance & HKSJ models (**5/5 automated verification tests passed**). Rewrote [`docs/manuscript_draft.md`](manuscript_draft.md) and rebuilt [`docs/manuscript_draft.pdf`](manuscript_draft.pdf) addressing all adversarial review points.
* **Step 5 (Next):** Fill in author/affiliation block, optionally email Pelland/Robinson, and submit to SportRxiv.
