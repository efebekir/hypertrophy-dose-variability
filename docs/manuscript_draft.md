# No Evidence That Higher Resistance Training Volume or Closer Proximity to Failure Widens Inter-Individual Hypertrophy Variability: A Secondary Meta-Analysis of Variation Across Two Open Datasets

**Efe Bekir Şenkardeş**  
*Independent Researcher — efebekirsen@gmail.com — ORCID: 0009-0005-5885-7271*  
*Preprint draft — Analysis plan, Python and R verification scripts, and reproducibility instructions are available in the companion repository.*

---

## Abstract

**Background:** Prior meta-analyses of variation comparing resistance training against non-training controls found minimal additive response heterogeneity in muscle hypertrophy, but whether higher weekly set volumes or training closer to momentary muscular failure widen between-participant variability remains untested.

**Methods:** We conducted a secondary meta-analysis of variation using raw group means, standard deviations (SDs), and sample sizes from two open datasets: Pelland et al. (2025) for weekly set volume (20 multi-arm hypertrophy studies; 70 non-redundant common-reference contrasts) and Robinson et al. (2024) for proximity to failure (26 multi-arm studies; 75 contrasts; 46 unique multi-arm trials total). Co-primary outcomes were baseline-adjusted within-study log variability ratios (ΔlnVR) and log coefficient of variation ratios (ΔlnCVR), synthesized via correlated hierarchical effects REML models with analytical shared-reference sampling covariances, CR2 sandwich standard errors, and Satterthwaite degrees of freedom (*df*), independently verified in R (`metafor` and `clubSandwich`). We also evaluated direct change-score SD ratios (lnVR_Δ) and translated ΔlnVR upper confidence bounds into implied excess individual-response SDs (SD_IR).

**Results:** Higher weekly volume produced a 2.8-percentage-point larger relative gain (log-ratio difference ΔlnRR = +0.028, 95% CI [+0.009, +0.047], *p* = 0.006) and closer proximity to failure a 2.0-percentage-point larger gain (+0.020, [+0.0004, +0.039], *p* = 0.046). Across all trials, neither variable widened between-participant SD: for weekly volume, ΔlnVR was +0.019 ([−0.058, +0.097], *p* = 0.605) and ΔlnCVR was −0.009 ([−0.082, +0.065], *p* = 0.808); for proximity to failure, ΔlnVR was +0.034 ([−0.059, +0.126], *p* = 0.458) and ΔlnCVR was +0.020 ([−0.067, +0.107], *p* = 0.645). Direct change-score SD ratios were null but imprecise (volume: *J* = 12, *p* = 0.355; proximity to failure: *J* = 6, *p* = 0.626). However, in post-hoc small-study and large-trial checks, proximity-to-failure trials showed a negative sample-size Egger slope (*p* = 0.031) and positive variability widening when restricted to larger arms (*n* ≥ 12 per arm, *J* = 10: ΔlnVR = +0.135, *p* = 0.009; ΔlnCVR = +0.106, *p* = 0.028), whereas volume remained null (*n* ≥ 12: ΔlnCVR = −0.033, *p* = 0.280).

**Conclusions:** Current multi-arm trial data provide no evidence that higher weekly volume or closer proximity to failure widens between-participant hypertrophy variability. However, because cross-sectional post-training SDs are heavily diluted by baseline anatomical differences, our confidence intervals rule out only large excess response SDs (≥7.1–9.9% of baseline muscle size) and cannot distinguish zero from modest excess variability of 2–5%.

---

## 1. Introduction

Individual variation in muscle hypertrophy after resistance training is often attributed to differences in volume tolerance or effort responsiveness. Observed spread in a single training arm, however, combines true inter-individual response differences with measurement error and random within-subject biological fluctuation (Atkinson & Batterham, 2015).

Meta-analysis of variation separates response heterogeneity from noise by comparing group SDs across randomized arms using the log variability ratio (lnVR) and the log coefficient of variation ratio (lnCVR), which adjusts for proportional mean–variance scaling (Nakagawa et al., 2015; Senior et al., 2020). Applying these estimators to resistance training trials, Steele et al. (2023) and a subsequent synthesis (Steele, 2026) compared trained groups against non-training controls and found little evidence for meaningful additive response heterogeneity in muscle hypertrophy.

Those syntheses evaluated resistance training versus non-training controls rather than differences in training dose. Two open-data meta-regressions have recently mapped mean hypertrophy dose-response relationships for weekly set volume (Pelland et al., 2025) and proximity to failure indexed by repetitions in reserve (RIR; Robinson et al., 2024). Both modeled mean hypertrophy, leaving dose-dependent variability untested.

We conducted a secondary meta-analysis of variation on both open datasets to test whether (1) higher weekly set volumes or (2) closer proximity to failure widen between-participant hypertrophy variability. Prior to running initial models, we drafted an analysis plan with four domain-motivated hypotheses: (H1) variability widens above a high-volume threshold (≥18 sets/week) relative to low-to-moderate volumes (≤15 sets/week); (H2) variability widens specifically in the near-failure zone (0–1 RIR vs. 2–5 RIR); (H3) trials scanning muscles <72 h post-session show inflated variability compared with trials confirmed ≥72 h post-session; and (H4) dose-dependent widening is larger in trained than untrained lifters. Because several estimators were revised after initial results were reviewed, we treat this as an analysis plan revised after methodological review rather than a third-party preregistration and document all revisions explicitly in Section 2.4.

---

## 2. Methods

### 2.1 Open Data Sources and Eligibility
Raw group summary data were obtained from the public Open Science Framework (OSF) repositories of Pelland et al. (2025; `osf.io/6z3xu`) and Robinson et al. (2024; `osf.io/7knsj`). We did not perform an independent literature search or risk-of-bias assessment; this study is a secondary re-analysis of those extracted datasets.

We restricted both datasets to hypertrophy outcomes with complete positive raw sample size (*n* > 2), pre- and post-training means, and pre- and post-training SDs (recovering SD from SE × √*n* where needed). In Pelland et al. (2025), 11 rows with zero fractional weekly sets were non-training control arms and were excluded from active dose contrasts, leaving 200 active rows across 34 studies, of which 20 studies (52 study–measure clusters; median arm *n* = 11, range 7–35) contained at least two arms differing in fractional weekly sets. In Robinson et al. (2024), all 140 hypertrophy rows across 26 studies (59 study–measure clusters; median arm *n* = 11, range 3–32) were complete and varied in average RIR. Programmatic verification across all included study identifiers (`included_studies.csv`) confirmed zero overlap among the 20 multi-arm volume studies and 26 RIR studies (46 unique multi-arm trials total).

### 2.2 Non-Redundant Contrasts and Effect Sizes
To avoid algebraic redundancy and sign-reversed shared-arm correlations from all-pairs contrasts in multi-arm trials, we constructed non-redundant common-reference contrasts within each study–measure cluster. The single lowest-dose arm (lowest fractional weekly sets in Pelland; highest average RIR in Robinson; ties broken by largest *n*, then smallest group ID) served as Arm 2, and each higher-dose arm served as Arm 1. This yielded *k* = 70 contrasts across *J* = 20 volume studies (median |Δ sets/week| = 6.0, range 1.4–36.0) and *k* = 75 contrasts across *J* = 26 RIR studies (median |Δ RIR| = 3.81, range 0.50–21.0). Positive values indicate larger variability in the higher-dose or closer-to-failure arm.

Following Nakagawa et al. (2015) and Senior et al. (2020), we computed small-sample bias-corrected post-training log variability ratios and log coefficient of variation ratios:

lnVR_post = ln(*s*₁,post / *s*₂,post) + 1/[2(*n*₁ − 1)] − 1/[2(*n*₂ − 1)]

lnCVR_post = ln(CV₁,post / CV₂,post) + 1/[2(*n*₁ − 1)] − 1/[2(*n*₂ − 1)]

where CV = *s* / mean, with independent-arm sampling variances *v*(lnVR_post) = 1/[2(*n*₁ − 1)] + 1/[2(*n*₂ − 1)] and *v*(lnCVR_post) = CV₁,post²/*n*₁ + 1/[2(*n*₁ − 1)] + CV₂,post²/*n*₂ + 1/[2(*n*₂ − 1)].

Because small-sample randomization can leave baseline SD imbalances between arms, we report baseline-adjusted ΔlnVR = lnVR_post − lnVR_pre and ΔlnCVR = lnCVR_post − lnCVR_pre as co-primary outcomes on equal footing. Using the paired-arm variance decomposition under mean–SD independence (Nakagawa et al., 2015; Senior et al., 2020):

*v*(ΔlnVR) = (1 − *r*²)/(*n*₁ − 1) + (1 − *r*²)/(*n*₂ − 1)

*v*(ΔlnCVR) = (CV₁,pre² + CV₁,post² − 2*r*·CV₁,pre·CV₁,post)/*n*₁ + (1 − *r*²)/(*n*₁ − 1) + (CV₂,pre² + CV₂,post² − 2*r*·CV₂,pre·CV₂,post)/*n*₂ + (1 − *r*²)/(*n*₂ − 1)

After applying the completeness filter, empirical pre–post correlations were back-calculated from rows reporting change-score SDs (or convertible SEs, *t*-values, or CIs via 2·*t*₀.₉₇₅,*n*−₁ quantiles), dropping values outside (−1, 1), and summarized by the *n*-weighted median (*r* = 0.904 in Pelland; *r* = 0.892 in Robinson). Because a single imputed *r* reduces *v*(ΔlnVR) substantially relative to post-only variance, we report full 95% CIs across *r* ∈ {0.50, 0.70, 0.85, 0.95}. We also computed ΔlnRR = ln(mean₁,post / mean₁,pre) − ln(mean₂,post / mean₂,pre) to verify mean hypertrophy differences in the same contrasts.

Five of 20 volume studies and five of 26 RIR studies used within-subject unilateral designs. For baseline-adjusted Δ ratios, cross-limb correlation of change scores is typically much smaller than raw anatomical size correlation, making *r*_limb = 0 a defensible primary specification alongside between-subject-only trials and cross-limb sensitivity across *r*_limb ∈ {0.00, 0.25, 0.50, 0.70} (rescaling both arm variances and shared-reference covariances consistently).

To quantify baseline-variance dilution on the appropriate scale, we translated the 95% CI upper bound *U* of ΔlnVR into the implied **excess** individual-response SD (% of baseline muscle size), √(SD_IR,high² − SD_IR,low²) = CV_pre · √(exp(2*U*) − 1) × 100%, using both overall and dimensionality-stratified median CV_pre (1D muscle thickness vs. 2D cross-sectional area / 3D volume). We also directly meta-analyzed change-score SD ratios (lnVR_Δ = ln(*s*_Δ,1 / *s*_Δ,2) + bias correction) on the subset of multi-arm studies reporting change-score SDs.

### 2.3 Statistical Synthesis, Secondary Models, and R Cross-Check
Contrasts were synthesized using correlated hierarchical effects (CHE) REML models (Pustejovsky & Tipton, 2022) with normal-theory plug-in shared-reference covariances for contrasts sharing a reference arm within a study–measure cluster, working correlation ρ = 0.6 across distinct measures within a study, CR2 sandwich standard errors, and Satterthwaite *df*. We report τ_total, *I*², and 95% prediction intervals alongside 95% CIs, and flag any test with Satterthwaite *df* < 4 as unreliable.

Because intercept-only contrasts average across heterogeneous dose differences, we also fit through-the-origin dose-standardized regressions (forcing zero effect at Δdose = 0) per +10 sets/week and per −3 RIR, plus continuous arm-level paired meta-regressions adjusted for duration and training status. To estimate the controlled direct effect of dose on log post-training SD, we fit an explicit-dummy study–measure fixed-effects WLS regression of bias-corrected log post-training SD on log post-training mean, bias-corrected log pre-training SD, log pre-training mean, and dose on dose-varying studies only (*J* = 20 and *J* = 26), weighted by 2(*n* − 1) with CR2 standard errors.

For H1, we compared contrasts crossing ≥18 sets/week strictly against contrasts within ≤15 sets/week (excluding 2 contrasts with upper arm 15.5–16 sets and 5 contrasts with both arms ≥18 sets). For H2, to avoid excluding 0–1 vs. 2–5 RIR pairs when a study also had a >5 RIR reference arm, we extracted direct 0–1 vs. 2–5 RIR pairs within every study–measure cluster (modeled with working correlation ρ = 0.6 rather than shared-reference plug-in covariance). Additional sensitivity checks included extreme-arm contrasts (zero shared arms), arm *n* ≥ 8 and large-trial *n* ≥ 12 / *n* ≥ 14 subsets, 1D thickness vs. 2D CSA / 3D volume subsets, baseline balance (using pre-training shared-reference covariances), uncoupled sample-size Egger regression on √(1/*n*₁ + 1/*n*₂) (Pustejovsky & Rodgers, 2019; reporting intercept, slope, and fitted value at the largest *n*), working correlation ρ ∈ [0.0, 0.9], leave-one-study-out (LOSO) bounds, and study-averaged univariate REML with Hartung–Knapp–Sidik–Jonkman (HKSJ) *t*-intervals.

All 10 primary CHE-REML + CR2 models and both explicit-dummy fixed-effects CR2 regressions were independently cross-checked in R using `metafor::rma.mv` and `clubSandwich::coef_test(vcov = "CR2")`. Across all 10 primary models, Python and R agreed to within `4.0 × 10⁻⁵` on point estimates, `3.8 × 10⁻⁵` on SEs, and `< 0.001` on Satterthwaite *df* (confirming identical numerical implementation of the working model, though not the correctness of working-covariance assumptions).

### 2.4 Revisions to the Initial Analysis Plan
Relative to the initial local plan (`docs/protocol.md`, drafted prior to v1 computation; full revision history preserved in the repository git log), the following changes were made after methodological review of v1/v2 outputs: replacing all-pairs contrasts with non-redundant common-reference contrasts; elevating ΔlnVR and ΔlnCVR to co-primary on equal footing; upgrading from CR1 (*df* = *J* − *p*) to CR2 + Satterthwaite *df*; adopting uniform pooled *r* (computed post-completeness filter) and exact *t*-quantiles for CI conversion; fitting dose regressions through the origin (including log dose-ratio scaling for volume); using explicit study–measure fixed-effect dummies in the arm-based mean–variance regression; dropping the arm-level quadratic (H1b, H2d) and dose × trained interaction tests (all null in v2) and omitting the natural-spline and lnRR S-curve tests; adding direct lnVR_Δ, excess SD_IR on the ΔlnVR scale, *n* ≥ 8, *n* ≥ 12 / *n* ≥ 14, and outcome-dimensionality checks; and cross-checking all primary models in R.

---

## 3. Results

### 3.1 Primary Variability Contrasts and Baseline-Variance Dilution
Within the same common-reference contrasts, higher weekly volume produced a 2.8-percentage-point larger relative gain (ΔlnRR = +0.028, *p* = 0.006), and closer proximity to failure showed a borderline 2.0-percentage-point larger gain (+0.020, 95% CI [+0.0004, +0.039], *p* = 0.046). Neither programming variable widened between-participant SD on either co-primary scale (ΔlnVR or ΔlnCVR; full estimates, heterogeneity τ, *I*², and 95% prediction intervals in Table 1 and Figure 1).

In Robinson et al. (2024), unadjusted post-training lnVR_post reached *p* = 0.047 (+0.135), alongside a pre-training baseline SD imbalance of lnVR_pre = +0.097 ([−0.003, +0.196], *p* = 0.056; lnCVR_pre = +0.070, *p* = 0.175); baseline adjustment reduced the estimate to ΔlnVR = +0.034 (*p* = 0.458). Pelland et al. (2025) was balanced at baseline (lnVR_pre = +0.016, *p* = 0.623; lnCVR_pre = +0.026, *p* = 0.312).

| Outcome Metric | Weekly Volume (Pelland; *J* = 20, *k* = 70) | Proximity to Failure (Robinson; *J* = 26, *k* = 75) |
| :--- | :--- | :--- |
| lnVR_post (unadjusted post SD ratio) | +0.040 [−0.047, +0.126], *df* = 16.3, *p* = 0.345; τ = 0.009, PI [−0.049, +0.129] | +0.135 [+0.002, +0.269], *df* = 22.8, *p* = 0.047; τ = 0.242, PI [−0.383, +0.654] |
| lnCVR_post (unadjusted post CV ratio) | +0.020 [−0.062, +0.102], *df* = 16.4, *p* = 0.610; τ = 0.000, PI [−0.062, +0.102] | +0.095 [−0.042, +0.232], *df* = 22.9, *p* = 0.163; τ = 0.226, PI [−0.391, +0.582] |
| **ΔlnVR (co-primary SD ratio)** | **+0.019 [−0.058, +0.097]**, *df* = 17.6, *p* = 0.605; τ = 0.147 (*I*² = 40.2%), PI [−0.300, +0.339] | **+0.034 [−0.059, +0.126]**, *df* = 22.8, *p* = 0.458; τ = 0.204 (*I*² = 52.2%), PI [−0.399, +0.466] |
| **ΔlnCVR (co-primary CV ratio)** | **−0.009 [−0.082, +0.065]**, *df* = 17.6, *p* = 0.808; τ = 0.142 (*I*² = 37.3%), PI [−0.316, +0.298] | **+0.020 [−0.067, +0.107]**, *df* = 22.2, *p* = 0.645; τ = 0.185 (*I*² = 46.1%), PI [−0.373, +0.412] |
| ΔlnRR (mean hypertrophy check) | +0.028 [+0.009, +0.047], *df* = 16.4, *p* = 0.006; τ = 0.037 (*I*² = 65.9%) | +0.020 [+0.0004, +0.039], *df* = 22.8, *p* = 0.046; τ = 0.041 (*I*² = 56.4%) |
| lnVR_Δ (direct change-score SD ratio) | +0.125 [−0.161, +0.411], *df* = 10.9, *p* = 0.355 (*J* = 12, *k* = 40) | −0.137 [−0.820, +0.545], *df* = 5.0, *p* = 0.626 (*J* = 6, *k* = 15) |

*Table 1. Co-primary within-study common-reference variability contrasts (CHE-REML with CR2 standard errors and Satterthwaite df, verified against R metafor and clubSandwich) and direct change-score SD ratios (lnVR_Δ).*

![Figure 1](../results/figures/fig1_primary_contrasts.png)
*Figure 1. Primary within-study high-dose vs. low-dose variability contrasts for weekly volume (A) and proximity to failure (B) using CR2 95% CIs.*

Median baseline CVs were 15.3% in Pelland (13.7% for 1D thickness; 18.5% for 2D CSA / 3D volume; 25.7% for fiber CSA) and 18.5% in Robinson (18.4% for 1D thickness; 18.8% for 2D CSA / 3D volume). On the ΔlnVR scale, the 95% CI upper bounds (+0.097 and +0.126) correspond to implied excess SD_IR bounds of 7.1% (volume) and 9.9% (proximity to failure) of baseline muscle size. By contrast, a practically meaningful excess SD_IR of 2–3% of baseline muscle size corresponds to ΔlnVR ≈ 0.009–0.019 in Pelland and ~0.013 in Robinson—well inside our ±0.08–0.09 CI half-widths. Direct change-score SD ratios (lnVR_Δ) were likewise null but imprecise (*J* = 12 and *J* = 6).

Through-the-origin dose-standardized regressions on raw Δsets were inconclusive in Pelland due to low Satterthwaite *df* (per +10 sets/week: ΔlnVR = +0.032 [−0.036, +0.100], ΔlnCVR = +0.002 [−0.085, +0.089], *df* = 3.4 < 4); using log dose-ratio scaling resolved the leverage (*df* = 9.7–9.8) and remained null (ΔlnVR = +0.064 [−0.010, +0.138], *p* = 0.081; ΔlnCVR = +0.022 [−0.053, +0.097], *p* = 0.521). For proximity to failure per −3 RIR, slopes were near zero (ΔlnVR = +0.010 [−0.033, +0.053], *df* = 5.1, *p* = 0.587; ΔlnCVR = −0.0003 [−0.043, +0.042], *p* = 0.984). Continuous arm-level paired regressions adjusted for duration and training status were also null (volume: ΔlnVR = +0.007, *p* = 0.612; ΔlnCVR = −0.017, *p* = 0.263; proximity to failure: ΔlnVR = +0.004, *p* = 0.816; ΔlnCVR = −0.010, *p* = 0.580). Explicit-dummy fixed-effects mean–variance regressions yielded null controlled direct dose slopes in both Pelland (−0.007 per +10 sets/week, [−0.077, +0.063], *p* = 0.811) and Robinson (−0.007 per −3 RIR, [−0.053, +0.040], *p* = 0.739), with imprecise within-cluster mean slopes (β_lnMean = +0.736 [−0.299, +1.771] and +1.361 [+0.323, +2.400]).

### 3.2 Domain Hypotheses (H1–H4) and Sensitivity Analyses
None of the four domain hypotheses were supported (Table 2; Figures 2–3). Comparing contrasts crossing ≥18 sets/week against those strictly within ≤15 sets/week (excluding 2 contrasts with upper arm 15.5–16 sets and 5 contrasts with both arms ≥18 sets) gave a difference of −0.053 ([−0.229, +0.122], *df* = 5.4, *p* = 0.477). Direct 0–1 vs. 2–5 RIR arm pairs (*J* = 8, *k* = 20) gave ΔlnCVR = +0.021 ([−0.169, +0.211], *df* = 5.6, *p* = 0.793). Trials confirmed ≥72 h post-session did not differ from other volume trials (*p* = 0.353), and training status did not moderate either volume (*p* = 0.065) or proximity to failure (*p* = 0.302).

| Hypothesis | Test (ΔlnCVR) | Estimate [95% CI] | *df* | *p*-value | *J* (*k*) |
| :--- | :--- | :--- | :---: | :---: | :---: |
| H1 (Volume ≥18) | Crosses ≥18 sets/wk vs. ≤15 sets/wk (diff) | −0.053 [−0.229, +0.122] | 5.4 | 0.477 | 17 (63) |
| H2 (Fatigue zone) | Direct 0–1 RIR vs. 2–5 RIR pairs | +0.021 [−0.169, +0.211] | 5.6 | 0.793 | 8 (20) |
| H2 (Strict failure) | 0 RIR vs. >0 RIR | −0.063 [−0.194, +0.069] | 11.4 | 0.318 | 15 (36) |
| H2 (Stimulus zone) | ≤5 RIR vs. >5 RIR | −0.008 [−0.151, +0.134] | 13.5 | 0.901 | 16 (34) |
| H3 (Swelling ≥72 h) | Pelland ≥72 h vs. other (diff) | +0.079 [−0.099, +0.258] | 12.5 | 0.353 | 20 (70) |
| H4 (Volume status) | Pelland trained − untrained | −0.135 [−0.279, +0.009] | 16.4 | 0.065 | 20 (70) |
| H4 (RIR status) | Robinson trained − untrained | +0.094 [−0.091, +0.280] | 19.4 | 0.302 | 26 (75) |

*Table 2. Domain hypothesis tests (H1–H4) on ΔlnCVR using CR2 standard errors and Satterthwaite df.*

![Figure 2](../results/figures/fig2_volume_dose_response.png)
*Figure 2. Arm-level weekly set volume vs. mean hypertrophy (A) and pre-to-post lnCVR (B).*

![Figure 3](../results/figures/fig3_rir_dose_response.png)
*Figure 3. Arm-level proximity to failure (RIR) vs. mean hypertrophy (A) and pre-to-post lnCVR (B).*

Weekly volume estimates remained near zero across all sensitivity specifications, including extreme-arm contrasts, between-subject trials, *n* ≥ 8 and *n* ≥ 12 arms, 1D vs. 2D/3D imaging, unilateral *r*_limb ∈ [0.00, 0.70], working correlation ρ ∈ [0.0, 0.9], *r* ∈ [0.50, 0.95], LOSO bounds, study-averaged HKSJ models, and uncoupled Egger regression (Table 3; Figure 4). Proximity-to-failure estimates were similarly near zero across design, imaging, *n* ≥ 8, *r*, and ρ checks, but diverged in sample-size checks: uncoupled Egger regression yielded a negative slope (−1.626, *df* = 5.3, *p* = 0.031) with a positive intercept (+0.692, *p* = 0.030; fitted value at largest *n* = +0.279), and directly restricting to larger trials (*n* ≥ 12 per arm; *J* = 10, *k* = 34) produced positive widening on both ΔlnVR (+0.135 [+0.044, +0.226], *p* = 0.009) and ΔlnCVR (+0.106 [+0.015, +0.197], *p* = 0.028), with a similar pattern at *n* ≥ 14 (*J* = 6: ΔlnVR = +0.149, *p* = 0.018; ΔlnCVR = +0.119, *p* = 0.050).

| Sensitivity / Additional Check | Weekly Volume (Pelland) | Proximity to Failure (Robinson) |
| :--- | :--- | :--- |
| Extreme-arm ΔlnVR / ΔlnCVR | +0.032 [−0.052, +0.117] / −0.001 [−0.080, +0.078] | +0.014 [−0.088, +0.116] / −0.007 [−0.104, +0.090] |
| Between-subject only ΔlnVR / ΔlnCVR | −0.006 [−0.101, +0.089] / −0.034 [−0.125, +0.056] | +0.043 [−0.073, +0.159] / +0.023 [−0.088, +0.135] |
| Arm *n* ≥ 8 only ΔlnVR / ΔlnCVR | +0.013 [−0.065, +0.091] / −0.013 [−0.088, +0.061] | +0.046 [−0.046, +0.137] / +0.032 [−0.055, +0.120] |
| Large trials (*n* ≥ 12) ΔlnVR / ΔlnCVR | −0.009 [−0.087, +0.068] / −0.033 [−0.098, +0.032] (*J*=10) | **+0.135 [+0.044, +0.226]** / **+0.106 [+0.015, +0.197]** (*J*=10) |
| 1D Thickness vs. 2D CSA/3D Vol (ΔlnVR) | −0.013 [−0.128, +0.102] vs. +0.059 [−0.014, +0.133] | +0.059 [−0.108, +0.225] vs. +0.012 [−0.119, +0.144] |
| *r* ∈ [0.50, 0.95] full 95% CI range (ΔlnVR) | [−0.061, +0.085] to [−0.058, +0.103] | [−0.037, +0.144] to [−0.075, +0.117] |
| Working correlation ρ ∈ [0.0, 0.9] (ΔlnCVR) | Range: −0.010 to −0.004 | Range: +0.014 to +0.022 |
| Unilateral *r*_limb ∈ [0.00, 0.70] (ΔlnCVR) | Range: −0.009 to +0.005 | Range: +0.017 to +0.020 |
| Leave-one-study-out (LOSO) range (ΔlnCVR) | [−0.029, +0.011] | [+0.004, +0.046] |
| Study-averaged HKSJ ΔlnVR | +0.013 [−0.066, +0.091] (*df*=19, *p*=0.739) | +0.041 [−0.056, +0.138] (*df*=25, *p*=0.396) |
| Study-averaged HKSJ ΔlnCVR | −0.009 [−0.089, +0.071] (*df*=19, *p*=0.814) | +0.027 [−0.071, +0.124] (*df*=25, *p*=0.579) |
| Uncoupled Egger (intercept; slope; max-*n* fit) | −0.098; +0.228 (*df*=5.3, *p*=0.578); −0.043 | +0.692; −1.626 (*df*=5.3, *p*=0.031); +0.279 |

*Table 3. Additional checks and sensitivity analyses across both ΔlnVR and ΔlnCVR.*

![Figure 4](../results/figures/fig4_sensitivity_multiverse.png)
*Figure 4. Sensitivity analysis of baseline-adjusted ΔlnCVR across design, sample-size, imaging-dimensionality, exposure, and pre–post correlation choices.*

---

## 4. Discussion

Across 46 multi-arm resistance training trials from two open datasets, higher weekly set volume produced larger mean hypertrophy (and closer proximity to failure showed a borderline positive mean effect, lower bound +0.0004) without statistically detectable widening of between-participant SD overall on either ΔlnVR or ΔlnCVR. For weekly volume, estimates remained near zero across common-reference contrasts, extreme-arm contrasts, between-subject trials, *n* ≥ 8 and *n* ≥ 12 subsets, log dose-ratio regressions, and explicit-dummy fixed-effects regressions. All primary Python CR2/Satterthwaite results replicated to four decimal places in R (`metafor` and `clubSandwich`).

The central interpretive limitation is low statistical sensitivity of cross-sectional SD ratios to moderate response heterogeneity. Because baseline between-participant CVs average 15–19%, a meaningful excess individual-response SD of 2–3% of baseline muscle size shifts ΔlnVR by only ~0.009–0.019—far smaller than our ±0.08–0.09 confidence interval half-widths. Consequently, these data rule out only large excess response SDs (≥7.1% of baseline size for volume and ≥9.9% for proximity to failure) and cannot establish that true dose-dependent heterogeneity is zero. Direct change-score SD ratios (lnVR_Δ) avoid baseline-size dilution but were available in only 12 volume studies and 6 RIR studies, yielding wide CIs; moreover, because observed change-score variance equals true response variance plus twice the measurement error variance (SD_Δ² = SD_IR² + 2·TE²), typical error attenuates lnVR_Δ toward zero.

Three additional constraints apply. First, group-level SD ratios cannot detect crossover or rank-order differences in which one individual grows more with high volume and another grows equally more with low volume; separating individual dose-response slopes from uniform effects requires replicated within-participant unilateral or crossover trials (Robinson et al., 2025). Second, between-study heterogeneity was moderate (τ = 0.14–0.20; 95% prediction intervals spanning roughly ±0.35), so individual protocols may still exhibit non-trivial variance shifts around the near-zero average. Third, in Robinson et al. (2024), both the negative uncoupled Egger slope (−1.626, *df* = 5.3, *p* = 0.031) and the direct large-trial subset (*n* ≥ 12 per arm, *J* = 10: ΔlnVR = +0.135, *p* = 0.009; ΔlnCVR = +0.106, *p* = 0.028) point toward positive variability widening in larger proximity-to-failure trials; because this was a post-hoc subset finding among multiple checks, it warrants cautious interpretation, but it cautions against treating the overall RIR null as definitive.

Finally, the baseline balance audit in Robinson et al. (2024)—where an unadjusted post-training lnVR_post of +0.135 (*p* = 0.047) coincided with a +0.097 pre-training SD imbalance (*p* = 0.056) and attenuated after baseline adjustment using imputed *r* (ΔlnVR = +0.034, *p* = 0.458)—illustrates that post-training SD comparisons alone can mislead in small-sample exercise trials.

---

## 5. Data, Code, and Transparency

Raw data were sourced from the public OSF repositories of Pelland et al. (2025; `https://osf.io/6z3xu/`) and Robinson et al. (2024; `https://osf.io/7knsj/`). Because those repositories carry unspecified licenses, raw spreadsheets are not redistributed verbatim; the companion repository provides a fetch script (`scripts/fetch_data.py`), the initial analysis plan (`docs/protocol.md`), the primary Python analysis script (`scripts/run_analysis.py`), additional checks (`scripts/additional_checks.py`), the independent R `metafor` + `clubSandwich` cross-check (`scripts/crosscheck_r.R`), figure generation (`scripts/make_figures.py`), and unit tests (`scripts/verify_stats.py`).

**AI Assistance Disclosure:** An AI coding and writing assistant was used to assist with literature metadata retrieval, Python and R statistical scripting, figure and PDF generation, and prose editing. The author defined the research scope and domain hypotheses (H1–H4), reviewed all analytical outputs and R cross-check verifications, and takes full responsibility for the integrity and interpretation of the work.

---

## References

- Atkinson, G., & Batterham, A. M. (2015). True and false interindividual differences in the physiological response to an intervention. *Experimental Physiology*, 100(6), 577–588. https://doi.org/10.1113/ep085070
- Nakagawa, S., Poulin, R., Mengersen, K., Reinhold, K., Engqvist, L., Lagisz, M., & Senior, A. M. (2015). Meta-analysis of variation: Ecological and evolutionary applications and beyond. *Methods in Ecology and Evolution*, 6(2), 143–152. https://doi.org/10.1111/2041-210x.12309
- Pelland, J. C., Remmert, J. F., Robinson, Z. P., Hinson, S. R., & Zourdos, M. C. (2025). The resistance training dose response: Meta-regressions exploring the effects of weekly volume and frequency on muscle hypertrophy and strength gains. *Sports Medicine*, 56, 481–505. https://doi.org/10.1007/s40279-025-02344-w
- Pustejovsky, J. E., & Rodgers, M. A. (2019). Testing for funnel plot asymmetry of standardized mean differences. *Research Synthesis Methods*, 10(1), 57–71. https://doi.org/10.1002/jrsm.1332
- Pustejovsky, J. E., & Tipton, E. (2022). Meta-analysis with robust variance estimation: Expanding the range of working models. *Prevention Science*, 23(3), 425–438. https://doi.org/10.1007/s11121-021-01246-3
- Robinson, Z. P., Pelland, J. C., Remmert, J. F., Refalo, M. C., Jukić, I., Steele, J., & Zourdos, M. C. (2024). Exploring the dose–response relationship between estimated resistance training proximity to failure, strength gain, and muscle hypertrophy: A series of meta-regressions. *Sports Medicine*, 54(9), 2209–2231. https://doi.org/10.1007/s40279-024-02069-2
- Robinson, Z. P., Steele, J., Helms, E. R., Trexler, E. T., Hall, M. E., Huang, C.-J., et al. (2025). The effect of resistance training volume on individual-level skeletal muscle adaptations: A novel replicated within-participant unilateral trial. *bioRxiv*. https://doi.org/10.1101/2025.07.24.666533
- Senior, A. M., Viechtbauer, W., & Nakagawa, S. (2020). Revisiting and expanding the meta-analysis of variation: The log coefficient of variation ratio. *Research Synthesis Methods*, 11(4), 553–567. https://doi.org/10.1002/jrsm.1423
- Steele, J. (2026). Little evidence for meaningful additive intervention effect heterogeneity of resistance training upon strength and hypertrophy: Evidence from causal inference and meta-analytic variance comparisons in a large dataset of randomised controlled trials. *SportRxiv*. https://doi.org/10.51224/sportrxiv.783
- Steele, J., Fisher, J. P., Smith, D., Schoenfeld, B. J., Yang, Y., & Nakagawa, S. (2023). Meta-analysis of variation in sport and exercise science: Examples of application within resistance training research. *Journal of Sports Sciences*, 41(17), 1617–1634. https://doi.org/10.1080/02640414.2023.2286748
