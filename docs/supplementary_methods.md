# Supplementary Methods

Companion technical documentation for:

*Weekly Resistance Training Volume Does Not Detectably Widen Hypertrophy Variability, Whereas Proximity-to-Failure Evidence Is Inconclusive: A Secondary Meta-Analysis of Variation Across Two Open Datasets* (Version 2; DOI: https://doi.org/10.51224/SportRxiv.1240)

---

## S1. Factorial Stratification, Tied References, and Contralateral-Limb Pairing Audit

All 45 multi-arm analysis clusters (19 weekly-volume papers from Pelland et al., 2026; 26 proximity-to-failure trial entries from 25 papers in Robinson et al., 2024) were audited across non-target experimental factors (sex, relative load, rest interval, frequency, and study design) so that contrasts compare training dose strictly within identical non-target strata. Complete study-level flags and laboratory groupings are listed in Supplementary Table S1 (`results/tables/table_s1_study_characteristics.csv`, preserving upstream OSF labels verbatim for traceability).

- **Factorial stratification exceptions:**
  - **Rissanen (2022)** (Robinson): 2×2 sex × velocity-loss design, stratified by sex to eliminate cross-sex comparisons (~40% baseline CSA gap).
  - **Lasevicius (2019)** (Robinson): 2×2 load (80% vs. 30% 1RM) × failure unilateral design, stratified by relative load.
  - **Nóbrega (2017)** (Robinson): 2×2 load (80% vs. 30% 1RM) × failure unilateral design, stratified by relative load. Both 30% 1RM arms carried an identical upstream coded average RIR (0.0) and were excluded; the verified 80% 1RM within-subject contrast (0.0 vs. 0.5 RIR, *n* = 14/14) was retained.
  - **Longo (2022)** (Pelland): single 28-participant, 4-protocol unilateral split-leg trial merged from two upstream entries into one mixed-design cluster stratified by rest interval (3.0 vs. 1.5 min).
  - **Evangelista (2021)** (Pelland): volume-equated split (2×/week) vs. full-body (4×/week) frequency trial contributing one contrast differing by four fractional indirect triceps sets (28 vs. 32 sets/week).
  - Note: Pelland's **Lasevicius (2019)** frequency trial is distinct from Robinson's **Lasevicius (2019)** load-by-failure trial.
- **Tied lowest-dose reference arms:**
  - Retained via full-rank spanning trees pairing each additional tied low-dose arm against the single highest-dose arm (shared-arm covariance captured by coherent **S**): **Da Silva (2018)** (5 contrasts) and **Sampson & Groeller (2015)** (1 contrast).
- **Verified equal-*n* contralateral-limb pairs (*r*_limb sensitivity):**
  - Applied exact variance factors (1 − *r*_limb²) for SD terms and −2*r*_limb·CV₁·CV₂/√(*n*₁*n*₂) for mean terms strictly to verified paired within-subject arm pairs:
    - **Pelland (4 contrasts):** Longo (2022) within rest cohorts, Sooneste (2013), and Hammarström (2020).
    - **Robinson (8 contrasts):** Lasevicius (2019) within load strata, Andersen (2021), Nóbrega (2017) within 80% 1RM, Santanielo (2020), and Lacerda (2019).
  - Between-subject pairs in mixed or >2-arm trials (**Barcelos 2018**, **Mitchell 2012**, **Van Vossel 2023**) were never scaled by *r*_limb.

---

## S2. Upstream Change-Score (`delta.sd`) Data-Integrity Filtering and Outcome Dimensionality

Prior to estimating empirical pre–post correlations (*r*_emp) or direct change-score SD ratios (lnVR_Δ), upstream change-score rows were filtered uniformly using two rules:

1. **Scale consistency between reported change means and `post.mean − pre.mean`:**
   - **Nóbrega (2017)** (Robinson): percentage change-score columns vs. cm² pre/post units.
   - **Lim (2019)** (Robinson): swapped Type 2 change means across two groups.
   - **Van Vossel (2023)** (Pelland): group 1 sign-flipped Type II change mean.
2. **Strict interior correlation bounds (`0 < r_i < 0.995`):**
   - **Lacerda (2019)** (Robinson): *r*_i = 1.0 (`delta.sd == |post.sd − pre.sd|`).
   - **Martorelli (2017)** (Robinson): group 20 *r*_i = −0.893.
   - **Amirthalingam (2016)** (Pelland): Biceps MT *r*_i = −0.538.
   - **Correa (2022)** and **Brigatto (2022)**: boundary correlation values (≥ 0.995).

**Resulting empirical pre–post correlations on clean active training arms:**
- **Pelland et al. (2026):** *n*-weighted median *r* = 0.941 (*n*_valid = 80; identical to *r* = 0.941 using directly reported change SDs alone, *n* = 65; study-balanced median = 0.916).
- **Robinson et al. (2024):** *n*-weighted median *r* = 0.902 (*n*_valid = 14; study-balanced median = 0.918, noting Martorelli 2017 contributed substantial *n*-weight).

**Outcome dimensionality mapping:** All hypertrophy outcome labels were mapped explicitly with no silent fallback, raising an error on any unrecognized label. Muscle circumference and unlabeled single-site pectoralis ultrasound were classified as 1D thickness alongside muscle-thickness outcomes; cross-sectional area and muscle volume were classified as 2D/3D outcomes; biopsy fiber CSA was kept distinct when stratifying whole-muscle imaging.

---

## S3. Coherent Sampling Covariance, Fixed-Effects Parameterization, and R Cross-Verification Scope

- **Coherent sampling covariance matrix (S):** Arm-decomposed study blocks account for shared-reference, shared-high, opposite-role, and cross-measure pairs with cross-measure correlation ρ (default 0.6). Matrices remained strictly positive-definite across all ρ ∈ [0, 0.9] without eigenvalue clamping:
  - Minimum eigenvalue at ρ = 0.9: **≥ 9.59 × 10⁻⁴** (Pelland) and **≥ 1.14 × 10⁻³** (Robinson).
- **Explicit-dummy fixed-effects (FE) mean–variance WLS models:** Regressed small-sample bias-corrected log post-training SD on log post-training mean, bias-corrected log pre-training SD, log pre-training mean, and dose using explicit study–measure–stratum dummy indicators and diagonal weights 2(*n* − 1):
  - **Pelland:** 56 parameters on 122 arms.
  - **Robinson:** 65 parameters on 138 arms (with sensitivity excluding Robinson 2022's *n* = 3 arm).
  - Note: Because most clusters are 2-arm, FE models are heavily parameterized and ignore multi-measure sampling covariance and random effects; conditioning on post-training mean may also introduce collider or errors-in-variables bias.
- **Independent R verification (`scripts/crosscheck_r.R`):** Verified all **34 CHE-REML+CR2 models** and both **FE-CR2 models** (4 parameters) in R (`metafor::rma.mv` and `clubSandwich::coef_test(vcov = "CR2")`):
  - 10 primary models (unadjusted post ratios, ΔlnVR, ΔlnCVR, and ΔlnRR across both datasets)
  - 2 log₂ dose-ratio regressions (Pelland)
  - 4 H2 direct spanning-tree models (0–1 vs. 2–5 RIR and 0–2 vs. >2–5 RIR)
  - 2 Robinson *n* ≥ 12 subset models
  - 8 conditional ANCOVA models (lnVR_post and lnCVR_post across both datasets, plus *n* < 12 / *n* ≥ 12 checks)
  - 4 uniform three-level laboratory-clustered models (overall and *n* ≥ 12)
  - 4 arm-clustered continuous paired regressions
  - Maximum Python-vs-R discrepancies: **≤ 5.3 × 10⁻⁶** on point estimates, **≤ 1.2 × 10⁻⁶** on SEs, and **≤ 0.001** on Satterthwaite *df*, with zero convergence warnings.
