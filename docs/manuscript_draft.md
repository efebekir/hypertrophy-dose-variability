# Higher Resistance Training Volume and Closer Proximity to Failure Do Not Widen Inter-Individual Hypertrophy Variability: A Meta-Analysis of Variation Across 46 Multi-Arm Trials

**Efe Bekir Şenkardeş**  
*Independent Researcher — efebekirsen@gmail.com — ORCID: 0009-0005-5885-7271*  
*Preprint draft — Preregistered protocol, analysis code, and reproducibility scripts available in the companion repository.*

---

## Abstract

**Background:** Coaches and researchers routinely attribute wide differences in resistance training outcomes to individualized volume tolerance or proximity-to-failure responsiveness. Prior meta-analyses of variation have compared resistance training against non-training controls and found minimal additive response heterogeneity, but whether higher weekly set volumes or training closer to momentary muscular failure widen inter-individual hypertrophy variability remains untested.

**Methods:** Following a pre-analysis locked protocol, we re-analyzed raw group-level means, standard deviations, and sample sizes from two open datasets: Pelland et al. (2025) for weekly set volume (20 multi-arm hypertrophy studies; 88 within-study high-vs-low volume contrasts; 200 active arms across 34 studies) and Robinson et al. (2024) for proximity to failure (26 multi-arm studies; 100 closer-vs-further repetitions-in-reserve [RIR] contrasts; 140 arms). Primary outcomes were within-study post-training log variability ratios (`lnVR_post`), log coefficient of variation ratios (`lnCVR_post`), and baseline-adjusted differences (`ΔlnVR`, `ΔlnCVR`), synthesized via correlated hierarchical effects REML models with study-level cluster-robust variance estimation against a pre-specified ±10% practical equivalence zone (`|ΔlnCVR| = 0.0953`). We also tested four pre-specified physiological hypotheses (non-linear widening above 18 sets/week, fatigue-zone widening at 0–1 vs. 2–5 RIR, post-session swelling confounding <72 h, and larger widening in trained lifters) alongside arm-based mean–variance regressions and post-hoc robustness checks.

**Results:** Higher weekly volume increased mean hypertrophy by 3.0% (`ΔlnRR = +0.030`, 95% CI `[+0.012, +0.048]`, *p* = 0.0024) and closer proximity to failure increased mean hypertrophy by 2.7% (`ΔlnRR = +0.026`, `[+0.011, +0.042]`, *p* = 0.0020). Neither lever widened relative variability. Baseline-adjusted `ΔlnCVR` fell entirely inside the ±10% equivalence zone for both weekly volume (`+0.004`, `[-0.031, +0.040]`, *p* = 0.806) and proximity to failure (`-0.005`, `[-0.087, +0.077]`, *p* = 0.899). Arm-based mean–variance regressions confirmed null dose slopes (*p* = 0.611 and *p* = 0.706). None of the four directional hypotheses were supported; in volume trials, trained lifters showed a modest opposite-sign interaction (`trained − untrained = -0.069`, `[-0.138, -0.001]`, *p* = 0.048). Results held across between-subject trials, whole-muscle imaging, extreme-arm contrasts, working correlations, and study-averaged Hartung–Knapp models.

**Conclusions:** Across 46 multi-arm trials, higher weekly volume and closer proximity to failure reliably increase average muscle growth without widening marginal inter-individual variability. Group-level variance data cannot rule out symmetric rank-order swaps between individuals, which require replicated within-participant designs, but they rule out large asymmetric divergence or widespread overreaching meltdowns at higher doses in short-to-medium-term trials.

---

## 1. Introduction

Program design in hypertrophy training leans heavily on the assumption that individuals diverge sharply in how they tolerate high weekly set volumes or training close to momentary muscular failure. When a training study reports muscle growth ranging from 0% to 20% across participants, that spread is often treated as direct evidence of "high responders" and "low responders." Yet observed spread in a single training arm mixes true inter-individual differences with measurement error and random within-subject biological fluctuation (Atkinson & Batterham, 2015).

Meta-analysis of variation separates true response heterogeneity from noise by comparing group standard deviations across randomized arms using the log variability ratio (`lnVR`) and the log coefficient of variation ratio (`lnCVR`), which accounts for mean–variance scaling (Nakagawa et al., 2015; Senior et al., 2020). Applying these estimators to resistance training trials, Steele et al. (2023) and a subsequent large-scale synthesis (Steele, 2026) compared trained groups against non-training controls and found little evidence for meaningful additive response heterogeneity in muscle hypertrophy.

Those syntheses answered whether resistance training *in general* widens variability relative to doing nothing, not whether *programming dose* does. Two open-data meta-regressions have recently mapped mean hypertrophy dose-response curves for weekly set volume (Pelland et al., 2025) and proximity to failure indexed by repetitions in reserve (RIR; Robinson et al., 2024). Both modeled mean outcomes (log ratio of means and standardized mean change), leaving dose-dependent response variability untested.

We used both open datasets to ask two primary questions: (1) do higher weekly set volumes increase inter-individual hypertrophy variability relative to lower volumes, and (2) does training closer to failure (lower RIR) increase inter-individual hypertrophy variability relative to stopping further from failure? Prior to computing any variance ratios, we locked four domain-informed hypotheses in a pre-analysis protocol:

- **H1 (High-volume threshold):** Variability remains flat or slightly compressed across low-to-moderate volumes (≤15 sets/week) and widens above a recovery threshold of ≥18 sets/week.
- **H2 (Fatigue vs. stimulus zones in RIR):** Mean growth follows a diminishing-returns curve that flattens near 0–5 RIR, whereas fatigue rises steeply near failure; consequently, variability widens specifically in the high-fatigue zone (0–1 RIR vs. 2–5 RIR).
- **H3 (Acute swelling confounder):** Trials scanning muscles <72 h after the final training session (or not reporting scan timing) exhibit inflated variability relative to trials confirmed ≥72 h post-session due to variable post-exercise edema.
- **H4 (Training status moderation):** Dose-dependent variability widening is larger in trained than untrained lifters, because untrained lifters achieve a larger fraction of their short-term growth ceiling even under suboptimal programming.

---

## 2. Methods

### 2.1 Protocol and Open Data Sources
All primary estimators, inclusion rules, hypotheses (H1–H4), sensitivity checks, and equivalence bounds were locked in a pre-analysis protocol (`docs/protocol.md`, v1.1) before any `lnVR` or `lnCVR` statistics were calculated. Data were downloaded directly from the public Open Science Framework (OSF) repositories of Pelland et al. (2025; `osf.io/6z3xu`, `Extracted_Data.xlsx`) and Robinson et al. (2024; `osf.io/7knsj`, `V2.PTF.Data.xlsx`).

We restricted both datasets to hypertrophy outcomes (`outcome == "Hypertrophy"`) with complete positive raw sample size (*n* > 2), pre- and post-training means, and pre- and post-training standard deviations (recovering SD from SE × √*n* where needed). In Pelland et al. (2025), 11 rows coded `sets.week.fractional == 0` were verified as non-training control arms (`CONT`, `CT`) and excluded from active dose contrasts, leaving 200 active rows across 34 studies, of which 20 studies (52 study–measure clusters; median arm *n* = 11, range 7–35) contained at least two arms differing in fractional weekly sets (88 high-vs-low pairwise contrasts; median |Δ sets/week| = 6.0, range 1.4–36.0). In Robinson et al. (2024), all 140 hypertrophy rows across 26 studies (59 study–measure clusters; median arm *n* = 11, range 3–32) were complete and contributed 100 closer-vs-further pairwise RIR contrasts (median |Δ RIR| = 3.81, range 0.50–21.0). One study (`Lasevicius 2019`) appeared in both datasets; because volume and RIR were analyzed separately, no data were double-counted. Zero duplicate `(study, measure, group)` rows existed in either dataset.

### 2.2 Effect Sizes and Sampling Variances
Within each `(study, measure)` cluster, every pair of active arms differing in dose was ordered so Arm 1 represented the higher dose (higher fractional weekly sets in Pelland; lower average RIR in Robinson) and Arm 2 represented the lower dose. Positive values therefore indicate greater variability in the higher-dose or closer-to-failure arm.

Following Nakagawa et al. (2015) and Senior et al. (2020), we computed small-sample bias-corrected post-training log variability ratios and log coefficient of variation ratios:

`lnVR_post = ln(s_1,post / s_2,post) + 1 / [2(n_1 − 1)] − 1 / [2(n_2 − 1)]`

`lnCVR_post = ln(CV_1,post / CV_2,post) + 1 / [2(n_1 − 1)] − 1 / [2(n_2 − 1)]`

where `CV = s / mean`, with independent-arm sampling variances `v(lnVR_post) = 1/[2(n_1 − 1)] + 1/[2(n_2 − 1)]` and `v(lnCVR_post) = CV_1,post²/n_1 + 1/[2(n_1 − 1)] + CV_2,post²/n_2 + 1/[2(n_2 − 1)]`.

Because small-sample randomization can leave baseline SD imbalances between arms, our primary estimands were the baseline-adjusted differences `ΔlnVR = lnVR_post − lnVR_pre` and `ΔlnCVR = lnCVR_post − lnCVR_pre`. Noting that `ΔlnCVR` equals the difference between each arm's paired pre-to-post `lnCVR`, we propagated pre–post correlation *r* directly through each arm's paired variance (Nakagawa et al., 2015; Senior et al., 2020):

`v(ΔlnVR) = (1 − r_1²)/(n_1 − 1) + (1 − r_2²)/(n_2 − 1)`

`v(ΔlnCVR) = (CV_1,pre² + CV_1,post² − 2·r_1·CV_1,pre·CV_1,post)/n_1 + (1 − r_1²)/(n_1 − 1) + (CV_2,pre² + CV_2,post² − 2·r_2·CV_2,pre·CV_2,post)/n_2 + (1 − r_2²)/(n_2 − 1)`

Empirical pre–post correlations were back-calculated from rows reporting change-score SDs (or convertible SEs, CIs, or *t*-values) and imputed using the *n*-weighted median (*r* = 0.903 in Pelland; *r* = 0.892 in Robinson), with sensitivity analyses across *r* ∈ {0.50, 0.70, 0.85, 0.95}. As a manipulation check that higher doses actually increased mean hypertrophy in the same contrasts, we also computed `ΔlnRR = ln(mean_1,post / mean_1,pre) − ln(mean_2,post / mean_2,pre)`.

### 2.3 Statistical Synthesis, Hypotheses, and Robustness Checks
Because multi-arm and multi-site studies contribute correlated contrasts, we synthesized contrasts using a correlated hierarchical effects (CHE) working variance–covariance matrix (Pustejovsky & Tipton, 2022) with within-study correlation `ρ = 0.6`, REML estimation of between-study (`τ²_study`) and within-study (`τ²_within`) heterogeneity, and study-level cluster-robust sandwich standard errors (CR1 with *J*/(*J* − 1) small-sample scaling and *t*-distributions on `df = J − p` degrees of freedom, where *J* is the number of independent studies).

To avoid forcing a fixed mean–variance exponent of 1 (implicit in `lnCVR`), we also fit an arm-based mean–variance regression (`ln(s_post) ~ ln(mean_post) + ln(s_pre) + ln(mean_pre) + dose`) using weighted within-`study × measure` fixed effects (absorbing all unit differences across MRI, ultrasound, and biopsy scales), weighted by `2(n − 1)` with study-clustered sandwich SEs.

Following equivalence-testing principles (Lakens et al., 2018), we pre-specified a ±10% shift in relative variability (`|ΔlnCVR| = ln(1.10) ≈ 0.0953`, corresponding to CV ratios of 0.91 to 1.10) as the smallest practically meaningful difference. A 95% CI falling entirely within `[-0.0953, +0.0953]` establishes practical equivalence to zero.

Pre-specified tests of H1–H4 comprised: contrasts crossing ≥18 sets/week (`high ≥ 18, low < 18`) vs. within ≤15 sets/week plus an arm-level quadratic volume term (H1); contrasts in the fatigue zone (`0–1` vs. `2–5 RIR`), strict failure (`0` vs. `>0 RIR`), and stimulus-threshold zone (`≤5` vs. `>5 RIR`) (H2); Pelland trials confirmed ≥72 h post-session (`72`, `≥72`, `72-120`, `168` h) vs. <72 h or not reported (H3); and stratified `trained` vs. `untrained` estimates with a formal interaction term in both datasets (H4). Pre-specified sensitivity analyses restricted models to between-subject parallel trials, whole-muscle imaging (excluding fiber biopsies), direct and total set definitions (Pelland), set-equated and rep-equated subsets (Robinson), the *r* grid, and leave-one-study-out (LOSO) influence bounds.

**Post-hoc reviewer-proofing checks** (implemented in a separate script, `scripts/reviewer_checks.py`) evaluated: (1) extreme-arm contrasts keeping only the single highest-vs-lowest arm per `(study, measure)` cluster (eliminating shared-arm overlap); (2) pooled baseline `lnVR_pre` and `lnCVR_pre` to audit randomization balance; (3) Egger-style small-study asymmetry (`ΔlnCVR ~ SE`); (4) sensitivity across `ρ ∈ {0.0, 0.2, 0.4, 0.6, 0.8, 0.9}`; (5) study-averaged univariate REML with Hartung–Knapp–Sidik–Jonkman (HKSJ) *t*-intervals across the *J* independent studies; and (6) an exploratory study-level breakdown of H4 in Pelland. All formulas and solver behaviors were verified via an automated test suite (`scripts/verify_stats.py`) checking textbook values, arm-swap antisymmetry, unit-scale invariance, and synthetic REML recovery.

---

## 3. Results

### 3.1 Mean Hypertrophy Sanity Check and Primary Variability Contrasts
Within the exact same contrasts used for variability analysis, higher weekly volume increased mean hypertrophy by 3.0% (`ΔlnRR = +0.030`, 95% CI `[+0.012, +0.048]`, *p* = 0.0024, *J* = 20, *k* = 88) and closer proximity to failure increased mean hypertrophy by 2.7% (`ΔlnRR = +0.026`, `[+0.011, +0.042]`, *p* = 0.0020, *J* = 26, *k* = 100).

Neither variable widened relative hypertrophy variability (Table 1; Figure 1). For weekly volume, baseline-adjusted `ΔlnCVR` was `+0.004` (`[-0.031, +0.040]`, *p* = 0.806), falling well inside the ±10% equivalence zone. Baseline-adjusted `ΔlnVR` was `+0.033` (`[-0.006, +0.072]`, *p* = 0.089)—also inside ±10%, with almost the entire 3.3% SD increase accounted for by the 3.0% increase in mean muscle size. For proximity to failure, baseline-adjusted `ΔlnCVR` was `-0.005` (`[-0.087, +0.077]`, *p* = 0.899), likewise falling entirely inside the ±10% equivalence zone. Unadjusted `lnVR_post` in Robinson appeared modestly elevated (`+0.094`, `[-0.014, +0.201]`, *p* = 0.084), but the post-hoc baseline audit revealed a pre-training imbalance of `lnVR_pre = +0.066` (`[-0.026, +0.157]`, *p* = 0.150) and `lnCVR_pre = +0.049` (`[-0.039, +0.138]`, *p* = 0.260); once adjusted for baseline, `ΔlnVR` dropped to `+0.007` (*p* = 0.873).

| Outcome Metric | Weekly Volume (Pelland; *J* = 20, *k* = 88) | Proximity to Failure (Robinson; *J* = 26, *k* = 100) |
| :--- | :--- | :--- |
| `lnVR_post` (unadjusted post SD ratio) | `+0.011 [-0.081, +0.102]`, *p* = 0.807 | `+0.094 [-0.014, +0.201]`, *p* = 0.084 |
| `lnCVR_post` (unadjusted post CV ratio) | `-0.009 [-0.096, +0.078]`, *p* = 0.829 | `+0.058 [-0.047, +0.163]`, *p* = 0.263 |
| `ΔlnVR` (baseline-adjusted SD ratio) | `+0.033 [-0.006, +0.072]`, *p* = 0.089 *(equiv. to 0)* | `+0.007 [-0.086, +0.101]`, *p* = 0.873 |
| `ΔlnCVR` (baseline-adjusted CV ratio) | **`+0.004 [-0.031, +0.040]`**, *p* = 0.806 *(equiv. to 0)* | **`-0.005 [-0.087, +0.077]`**, *p* = 0.899 *(equiv. to 0)* |
| `ΔlnRR` (mean hypertrophy check) | **`+0.030 [+0.012, +0.048]`**, *p* = 0.0024 | **`+0.026 [+0.011, +0.042]`**, *p* = 0.0020 |

*Table 1. Primary within-study high-dose vs. low-dose variability contrasts (CHE-REML with study-level CR1 sandwich 95% CIs). Equivalence evaluated against ±0.0953 (±10% CV ratio).*

![Figure 1](../results/figures/fig1_primary_contrasts.png)
*Figure 1. Primary within-study high-dose vs. low-dose variability contrasts for weekly volume (A) and proximity to failure (B). Shaded green band marks the pre-specified ±10% practical equivalence zone (`[-0.0953, +0.0953]`).*

Arm-based within-cluster fixed-effects mean–variance regressions corroborated these findings. Controlling for `ln(mean_post)`, `ln(s_pre)`, and `ln(mean_pre)`, dose slopes on `ln(s_post)` were `+0.015` per +10 sets/week (`[-0.045, +0.075]`, *p* = 0.611, *J* = 34) in Pelland and `-0.007` per −3 RIR (`[-0.043, +0.029]`, *p* = 0.706, *J* = 26) in Robinson.

### 3.2 Pre-Specified Domain Hypotheses (H1–H4)
None of the four pre-specified directional hypotheses were supported (Table 2; Figures 2–3). Contrasts crossing ≥18 sets/week showed a slight negative point estimate (`ΔlnCVR = -0.035`, `[-0.097, +0.026]`, *p* = 0.211, *J* = 7), and the arm-level quadratic volume term was null (`+0.012`, `[-0.014, +0.038]`, *p* = 0.356, *J* = 34). In Robinson, mean hypertrophy displayed the expected diminishing-returns curve toward 0–2 RIR (Figure 3A), but variability did not widen in the 0–1 vs. 2–5 RIR fatigue zone (`-0.006`, `[-0.217, +0.205]`, *p* = 0.947, *J* = 8; wide CI) or under strict 0 RIR failure (`-0.061`, `[-0.203, +0.081]`, *p* = 0.375, *J* = 15). Trials confirmed ≥72 h post-session in Pelland did not show lower variability than <72 h or unreported trials (`+0.046` vs. `-0.014`, difference *p* = 0.133).

For H4, training status did not moderate proximity-to-failure variability (`trained − untrained = +0.021`, `[-0.148, +0.189]`, *p* = 0.803). In weekly volume trials, however, the interaction ran opposite to our directional prediction: trained lifters showed slightly narrower variability at higher volume (`-0.033`, `[-0.089, +0.023]`, *J* = 9) compared with untrained lifters (`+0.028`, `[-0.005, +0.061]`, *J* = 11; difference `-0.069`, `[-0.138, -0.001]`, *p* = 0.048).

| Hypothesis | Test (`ΔlnCVR`) | Estimate [95% CI] | *p*-value | *J* (*k*) |
| :--- | :--- | :--- | :---: | :---: |
| **H1 (Volume ≥18)** | Crosses ≥18 sets/wk (`high ≥ 18, low < 18`) | `-0.035 [-0.097, +0.026]` | 0.211 | 7 (23) |
| **H1 (Ref ≤15)** | Strictly within ≤15 sets/wk | `+0.025 [-0.021, +0.072]` | 0.260 | 15 (48) |
| **H2 (Fatigue zone)** | `0–1 RIR` vs. `2–5 RIR` | `-0.006 [-0.217, +0.205]` | 0.947 | 8 (20) |
| **H2 (Strict failure)** | `0 RIR` vs. `>0 RIR` | `-0.061 [-0.203, +0.081]` | 0.375 | 15 (48) |
| **H2 (Stimulus zone)** | `≤5 RIR` vs. `>5 RIR` | `-0.024 [-0.148, +0.101]` | 0.692 | 16 (47) |
| **H3 (Swelling ≥72h)** | Pelland `≥72 h` vs. `<72 h / NR` (diff) | `+0.060 [-0.020, +0.140]` | 0.133 | 20 (88) |
| **H4 (Volume status)** | Pelland `trained − untrained` | `-0.069 [-0.138, -0.001]` | 0.048 | 20 (88) |
| **H4 (RIR status)** | Robinson `trained − untrained` | `+0.021 [-0.148, +0.189]` | 0.803 | 26 (100) |

*Table 2. Pre-specified domain hypothesis tests (H1–H4) on baseline-adjusted `ΔlnCVR`.*

![Figure 2](../results/figures/fig2_volume_dose_response.png)
*Figure 2. Arm-level weekly set volume vs. mean hypertrophy (A) and pre-to-post variability shift `lnCVR` (B), with pre-specified low (≤5), moderate (6–15), and high-volume (≥18 sets/wk) zones.*

![Figure 3](../results/figures/fig3_rir_dose_response.png)
*Figure 3. Arm-level proximity to failure (RIR) vs. mean hypertrophy (A) and pre-to-post variability shift `lnCVR` (B), highlighting the 0–1 RIR fatigue zone vs. 2–5 RIR and >5 RIR.*

### 3.3 Sensitivity Analyses and Post-Hoc Robustness Checks
Primary estimates were stable across all pre-specified sensitivity specifications (Figure 4) and post-hoc checks (Table 3). Restricting to between-subject parallel trials, whole-muscle imaging, direct or total set counts, or *r* ∈ [0.50, 0.95] kept every Pelland estimate inside the ±10% equivalence zone and every Robinson estimate near zero. Dropping any single study (LOSO) shifted `ΔlnCVR` only within `[-0.004, +0.013]` for volume and `[-0.018, +0.017]` for RIR. Eliminating shared-arm overlap via extreme-arm contrasts and collapsing to one study-averaged observation per trial with HKSJ *t*-intervals yielded nearly identical point estimates (`+0.004` to `+0.006` for volume; `-0.002` to `+0.008` for RIR). Egger-style regression showed no small-study asymmetry in Pelland (*p* = 0.981) and a negative slope in Robinson (`-2.125`, *p* = 0.023), indicating that smaller RIR trials tended to report slightly *narrower* relative variability closer to failure.

| Robustness Check (`ΔlnCVR`) | Weekly Volume (Pelland) | Proximity to Failure (Robinson) |
| :--- | :--- | :--- |
| Extreme-arm only (zero shared arms) | `+0.004 [-0.038, +0.045]`, *p* = 0.858 (*J*=20, *k*=52) | `-0.002 [-0.097, +0.094]`, *p* = 0.969 (*J*=26, *k*=59) |
| Study-averaged REML + HKSJ | `+0.006 [-0.067, +0.078]`, *p* = 0.874 (*J*=20) | `+0.008 [-0.086, +0.103]`, *p* = 0.855 (*J*=26) |
| Working correlation `ρ ∈ [0.0, 0.9]` | Range: `+0.004` to `+0.009` (all equiv. to 0) | Range: `-0.018` to `-0.004` |
| Leave-one-study-out (LOSO) range | `[-0.004, +0.013]` | `[-0.018, +0.017]` |
| Egger small-study slope (`ΔlnCVR ~ SE`) | `-0.011 [-0.933, +0.911]`, *p* = 0.981 | `-2.125 [-3.937, -0.314]`, *p* = 0.023 |

*Table 3. Post-hoc reviewer-proofing robustness checks on `ΔlnCVR`.*

![Figure 4](../results/figures/fig4_sensitivity_multiverse.png)
*Figure 4. Mini-multiverse sensitivity analysis of baseline-adjusted `ΔlnCVR` across pre-specified design, imaging, exposure, training-status, and pre–post correlation choices.*

---

## 4. Discussion

Across 46 multi-arm resistance training trials, higher weekly set volumes and closer proximity to failure increased average muscle hypertrophy by 2.7–3.0% without widening marginal inter-individual variability. Both primary baseline-adjusted `ΔlnCVR` estimates sat within 0.5% of zero and fell entirely inside our pre-specified ±10% equivalence zone. Together with prior RT-vs-control variance syntheses (Steele et al., 2023; Steele, 2026), these results indicate that population-level hypertrophy spread is remarkably stable not only between training and non-training, but also across large differences in weekly volume and set effort.

Why did neither high volumes (≥18 sets/week) nor near-failure training (0–1 RIR) produce the expected widening of response variability? One likely explanation lies in trial ecology. Most included trials lasted 6–14 weeks (median 8–10 weeks) and trained one or two isolated muscle groups in supervised, healthy volunteers. Under those conditions, systemic fatigue, joint stress, and lifestyle recovery constraints rarely accumulate to the point where a subset of lifters overreach and regress while others keep growing. Whether multi-month, high-volume, full-body programs generate asymmetric divergence in free-living lifters remains an open empirical question.

The lone unexpected signal—an exploratory reversal of H4 in volume trials (`trained − untrained = -0.069`, *p* = 0.048)—suggests a testable physiological mechanism: **habitual-volume mismatch**. Trained participants enter trials with heterogeneous pre-study training volumes. When randomized to a low-volume arm, lifters accustomed to high habitual volumes may partially detrain while previously low-volume lifters still grow, inflating low-volume arm spread; conversely, a high-volume arm exceeds most participants' habitual baseline, producing more uniform positive growth (`ΔlnCVR < 0`). Consistent with this hypothesis, among the four trained studies reporting habitual weekly sets, `Bickel 2011` (habitual 27 sets/week; assigned to 3 vs. 9 sets) showed `ΔlnCVR = -0.167` and Aube et al. (2022; habitual 13.5 sets/week; assigned to 12 vs. 24 sets) showed `ΔlnCVR = -0.108`. Because this finding opposed our pre-specified direction, sat near *p* = 0.05 with *J* = 9 trained studies, and became non-significant under conservative study-averaged HKSJ intervals (`trained = -0.030`, *p* = 0.614), it should be treated strictly as hypothesis-generating.

Two methodological limitations warrant explicit attention. First, group-level `lnVR` and `lnCVR` test *marginal* variance, not individual treatment-by-subject interactions. Equal group SDs rule out asymmetric divergence (such as a fat tail of non-responders or overreachers at high doses), but cannot rule out symmetric rank-order swaps in which one lifter responds better to high volume and another responds equally better to low volume. Separating rank-order swaps from uniform dose-response requires replicated within-participant unilateral or crossover trials (e.g., Robinson et al., 2025). Second, while overall primary estimates were tightly powered, narrow regime subsets (≥18 sets/week: *J* = 7; 0–1 vs. 2–5 RIR: *J* = 8) had wide confidence intervals and cannot rule out moderate regime-specific effects.

Finally, our baseline audit illustrates a practical methodological lesson: in Robinson et al. (2024), an unadjusted post-training `lnVR_post` of `+0.094` was driven almost entirely by a `+0.066` pre-training SD imbalance between arms and vanished once baseline-adjusted (`ΔlnVR = +0.007`). Future meta-analyses of variation in small-sample exercise trials should report baseline-adjusted `ΔlnVR`/`ΔlnCVR` alongside arm-based mean–variance regressions rather than relying on post-training SDs alone.

---

## 5. Data, Code, and Transparency

All raw data were sourced from the public OSF repositories of Pelland et al. (2025; `https://osf.io/6z3xu/`) and Robinson et al. (2024; `https://osf.io/7knsj/`). Because those OSF repositories carry unspecified licenses, raw spreadsheets are not redistributed verbatim; instead, the companion repository provides a reproducible fetch script (`scripts/fetch_data.py`), the locked pre-analysis protocol (`docs/protocol.md`), the primary analysis script (`scripts/run_analysis.py`), post-hoc robustness checks (`scripts/reviewer_checks.py`), figure generation (`scripts/make_figures.py`), and an automated mathematical verification suite (`scripts/verify_stats.py`).

**AI Assistance Disclosure:** An AI coding and writing assistant was used to assist with literature metadata retrieval, Python statistical scripting, figure and PDF generation, and prose editing. The author defined the research scope and pre-specified physiological hypotheses (H1–H4), reviewed all analytical outputs and automated mathematical verification checks, and takes full responsibility for the integrity and interpretation of the work.

---

## References

- Atkinson, G., & Batterham, A. M. (2015). True and false interindividual differences in the physiological response to an intervention. *Experimental Physiology*, 100(6), 577–588. https://doi.org/10.1113/ep085070
- Aube, D., Wadhi, T., Rauch, J., Anand, A., Barakat, C., Pearson, J., Bradshaw, J., Zazzo, S., Ugrinowitsch, C., & De Souza, E. O. (2022). Progressive resistance training volume: Effects on muscle thickness, mass, and strength adaptations in resistance-trained individuals. *Journal of Strength and Conditioning Research*, 36(3), 600–607. https://doi.org/10.1519/jsc.0000000000003524
- Lakens, D., Scheel, A. M., & Isager, P. M. (2018). Equivalence testing for psychological research: A tutorial. *Advances in Methods and Practices in Psychological Science*, 1(2), 259–269. https://doi.org/10.1177/2515245918770963
- Nakagawa, S., Poulin, R., Mengersen, K., Reinhold, K., Engqvist, L., Lagisz, M., & Senior, A. M. (2015). Meta-analysis of variation: Ecological and evolutionary applications and beyond. *Methods in Ecology and Evolution*, 6(2), 143–152. https://doi.org/10.1111/2041-210x.12309
- Pelland, J. C., Remmert, J. F., Robinson, Z. P., Hinson, S. R., & Zourdos, M. C. (2025). The resistance training dose response: Meta-regressions exploring the effects of weekly volume and frequency on muscle hypertrophy and strength gains. *Sports Medicine*, 56, 481–505. https://doi.org/10.1007/s40279-025-02344-w
- Pustejovsky, J. E., & Tipton, E. (2022). Meta-analysis with robust variance estimation: Expanding the range of working models. *Prevention Science*, 23(3), 425–438. https://doi.org/10.1007/s11121-021-01246-3
- Robinson, Z. P., Pelland, J. C., Remmert, J. F., Refalo, M. C., Jukić, I., Steele, J., & Zourdos, M. C. (2024). Exploring the dose–response relationship between estimated resistance training proximity to failure, strength gain, and muscle hypertrophy: A series of meta-regressions. *Sports Medicine*, 54(9), 2209–2231. https://doi.org/10.1007/s40279-024-02069-2
- Robinson, Z. P., Steele, J., Helms, E. R., Trexler, E. T., Hall, M. E., Huang, C.-J., et al. (2025). The effect of resistance training volume on individual-level skeletal muscle adaptations: A novel replicated within-participant unilateral trial. *bioRxiv*. https://doi.org/10.1101/2025.07.24.666533
- Senior, A. M., Viechtbauer, W., & Nakagawa, S. (2020). Revisiting and expanding the meta-analysis of variation: The log coefficient of variation ratio. *Research Synthesis Methods*, 11(4), 553–567. https://doi.org/10.1002/jrsm.1423
- Steele, J. (2026). Little evidence for meaningful additive intervention effect heterogeneity of resistance training upon strength and hypertrophy: Evidence from causal inference and meta-analytic variance comparisons in a large dataset of randomised controlled trials. *SportRxiv*. https://doi.org/10.51224/sportrxiv.783
- Steele, J., Fisher, J. P., Smith, D., Schoenfeld, B. J., Yang, Y., & Nakagawa, S. (2023). Meta-analysis of variation in sport and exercise science: Examples of application within resistance training research. *Journal of Sports Sciences*, 41(17), 1617–1634. https://doi.org/10.1080/02640414.2023.2286748
