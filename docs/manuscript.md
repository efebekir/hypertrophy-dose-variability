# Weekly Resistance Training Volume Does Not Detectably Widen Hypertrophy Variability, Whereas Proximity-to-Failure Evidence Is Inconclusive: A Secondary Meta-Analysis of Variation Across Two Open Datasets

**Efe Bekir Şenkardeş**  
*Independent Researcher — efebekirsen@gmail.com — ORCID: 0009-0005-5885-7271*  
*Preprint — This manuscript has not been peer reviewed.*

**Author Agreement:** The author agrees to the sharing of this preprint on SportRχiv.  
**Please cite as:** Şenkardeş, E. B. (2026). Weekly Resistance Training Volume Does Not Detectably Widen Hypertrophy Variability, Whereas Proximity-to-Failure Evidence Is Inconclusive: A Secondary Meta-Analysis of Variation Across Two Open Datasets. *SportRχiv*.  
**Keywords:** resistance training, muscle hypertrophy, meta-analysis of variation, weekly set volume, proximity to failure, inter-individual variability

---

## Abstract

**Background:** Meta-analyses of variation comparing resistance training against non-training controls report minimal additive response heterogeneity in muscle hypertrophy, but whether higher weekly set volumes or training closer to failure widen between-participant variability remains untested.

**Methods:** We performed a secondary meta-analysis of variation using raw group means, standard deviations (SDs), and sample sizes from two open datasets: Pelland et al. (2025) for weekly set volume (20 multi-arm hypertrophy studies; 70 non-redundant common-reference contrasts) and Robinson et al. (2024) for proximity to failure (26 multi-arm studies; 75 contrasts; 46 unique multi-arm trials total). Co-primary outcomes were baseline-adjusted within-study log variability ratios (ΔlnVR) and log coefficient of variation ratios (ΔlnCVR), synthesized via correlated hierarchical effects REML models with analytical shared-reference covariances, CR2 standard errors, and Satterthwaite degrees of freedom (*df*), independently verified across 15 REML+CR2 models in R (`metafor` and `clubSandwich`).

**Results:** Higher weekly volume increased mean hypertrophy (ΔlnRR = +0.028, 95% CI [+0.009, +0.046], *p* = 0.005), and closer proximity to failure showed a borderline positive mean effect (+0.020 [+0.0004, +0.039], *p* = 0.046). Across all trials, weekly volume did not detectably widen variability (ΔlnVR = +0.021 [−0.058, +0.101], *p* = 0.577; ΔlnCVR = −0.008 [−0.083, +0.067], *p* = 0.822) and remained null across all sensitivity checks, including larger arms (*n* ≥ 12: ΔlnCVR = −0.031). Proximity to failure was likewise null overall (ΔlnVR = +0.034 [−0.059, +0.126], *p* = 0.458; ΔlnCVR = +0.020 [−0.067, +0.107], *p* = 0.645), but exhibited a sample-size gradient (uncoupled Egger slope −1.626, *p* = 0.031; *n* ≥ 12 subset, *J* = 10: ΔlnVR = +0.135, *p* = 0.009; ΔlnCVR = +0.106, *p* = 0.028) concentrated in four velocity-loss trials from a single laboratory (other six large trials: ΔlnVR = +0.074, ΔlnCVR = +0.051, both *p* > 0.17) alongside negative small-trial outliers.

**Conclusions:** Current multi-arm trial data show no detectable widening of hypertrophy variability from higher weekly set volume, although baseline anatomical variance limits sensitivity to modest excess individual-response SDs (2–5% of baseline size; upper CI bound 7.2%). Evidence for proximity to failure is inconclusive due to a sample-size- and laboratory-clustered signal requiring independent, adequately powered replication.

---

## 1. Introduction

Interest in individualized resistance training prescription often rests on the observation that muscle hypertrophy varies widely across participants within a training arm, yet single-arm spread combines true inter-individual response differences with measurement error and random within-subject biological fluctuation (Atkinson & Batterham, 2015; Steele et al., 2023). Meta-analysis of variation separates response heterogeneity from noise by comparing group SDs across randomized arms using the log variability ratio (lnVR) and the log coefficient of variation ratio (lnCVR), which adjusts for proportional mean–variance scaling (Nakagawa et al., 2015; Senior et al., 2020). Applying these estimators to resistance training trials, Steele et al. (2023) and a subsequent synthesis (Steele, 2026) compared trained groups against non-training controls and found little evidence for meaningful additive response heterogeneity in muscle hypertrophy.

Those syntheses evaluated resistance training versus non-training controls rather than differences in training dose. Two open-data meta-regressions have recently mapped mean hypertrophy dose-response relationships for weekly set volume (Pelland et al., 2025) and proximity to failure indexed by repetitions in reserve (RIR; Robinson et al., 2024). Both modeled mean hypertrophy, leaving dose-dependent variability untested.

We conducted a secondary meta-analysis of variation on both open datasets to test whether (1) higher weekly set volumes or (2) closer proximity to failure widen between-participant hypertrophy variability. Prior to running initial models, we drafted an analysis plan with four domain-motivated hypotheses: (H1) variability widens above a high-volume threshold (≥18 sets/week) relative to low-to-moderate volumes (≤15 sets/week); (H2) variability widens specifically in the near-failure zone (0–1 RIR vs. 2–5 RIR); (H3) trials scanning muscles <72 h post-session show inflated variability compared with trials confirmed ≥72 h post-session; and (H4) dose-dependent widening is larger in trained than untrained lifters. Because several estimators were revised after initial results were reviewed, we treat this as an analysis plan revised after methodological review rather than a third-party preregistration and document all revisions explicitly in Section 2.4.

---

## 2. Methods

### 2.1 Open Data Sources and Eligibility
Raw group summary data were obtained from the public Open Science Framework (OSF) repositories of Pelland et al. (2025; `osf.io/6z3xu`) and Robinson et al. (2024; `osf.io/7knsj`). We did not perform an independent literature search or risk-of-bias assessment; this study is a secondary re-analysis of those extracted datasets.

We restricted both datasets to hypertrophy outcomes with complete positive raw sample size (*n* > 2), pre- and post-training means, and pre- and post-training SDs (recovering SD from SE × √*n* where needed). In Pelland et al. (2025), 10 complete rows with zero fractional weekly sets were non-training control arms and were excluded from active dose contrasts, leaving 200 active rows across 34 studies, of which 20 studies (52 study–measure clusters; median arm *n* = 11, range 7–35) contained at least two arms differing in fractional weekly sets. In Robinson et al. (2024), all 140 hypertrophy rows across 26 studies (59 study–measure clusters; median arm *n* = 11, range 3–32) were complete and varied in average RIR. Programmatic verification across normalized full author strings, years, and same-year fuzzy string matching (`included_studies.csv`) confirmed zero cross-dataset overlap among the 20 multi-arm volume studies and 26 RIR studies (46 unique multi-arm trial entries total; within datasets, Longo 2022 contributes two distinct cohorts coded as between-subject in Pelland and Pareja-Blanco 2020 contributes separate squat and bench-press trials in Robinson).

### 2.2 Non-Redundant Contrasts and Effect Sizes
To avoid algebraic redundancy and sign-reversed shared-arm correlations from all-pairs contrasts in multi-arm trials, we constructed non-redundant common-reference contrasts within each study–measure cluster. The single lowest-dose arm (lowest fractional weekly sets in Pelland; highest average RIR in Robinson; ties broken by largest *n*, then smallest group ID) served as Arm 2, and each higher-dose arm served as Arm 1. This yielded *k* = 70 contrasts across *J* = 20 volume studies (median |Δ sets/week| = 6.0, range 1.4–36.0) and *k* = 75 contrasts across *J* = 26 RIR studies (median |Δ RIR| = 4.19, range 0.50–21.0). Positive values indicate larger variability in the higher-dose or closer-to-failure arm.

Following Nakagawa et al. (2015) and Senior et al. (2020), we computed small-sample bias-corrected post-training log variability ratios and log coefficient of variation ratios:

> lnVR_post = ln(*s*₁,post / *s*₂,post) + 1/[2(*n*₁ − 1)] − 1/[2(*n*₂ − 1)]
> lnCVR_post = ln(CV₁,post / CV₂,post) + 1/[2(*n*₁ − 1)] − 1/[2(*n*₂ − 1)]

where CV = *s* / mean, with independent-arm sampling variances *v*(lnVR_post) = 1/[2(*n*₁ − 1)] + 1/[2(*n*₂ − 1)] and *v*(lnCVR_post) = CV₁,post²/*n*₁ + 1/[2(*n*₁ − 1)] + CV₂,post²/*n*₂ + 1/[2(*n*₂ − 1)].

Because small-sample randomization can leave baseline SD imbalances between arms, we report baseline-adjusted ΔlnVR = lnVR_post − lnVR_pre and ΔlnCVR = lnCVR_post − lnCVR_pre as co-primary outcomes on equal footing. Using the paired-arm variance decomposition under mean–SD independence (Nakagawa et al., 2015; Senior et al., 2020):

> *v*(ΔlnVR) = (1 − *r*²)/(*n*₁ − 1) + (1 − *r*²)/(*n*₂ − 1)
> *v*(ΔlnCVR) = (CV₁,pre² + CV₁,post² − 2*r*·CV₁,pre·CV₁,post)/*n*₁ + (1 − *r*²)/(*n*₁ − 1) + (CV₂,pre² + CV₂,post² − 2*r*·CV₂,pre·CV₂,post)/*n*₂ + (1 − *r*²)/(*n*₂ − 1)

After applying the completeness filter, empirical pre–post correlations were back-calculated from rows reporting change-score SDs (or convertible SEs, CIs via 2·*t*₀.₉₇₅,*n*−₁ quantiles, or *t*-values, excluding censored *p*-values), dropping values outside (−1, 1), and summarized by the *n*-weighted median (*r* = 0.941 in Pelland; *r* = 0.892 in Robinson). Because a single imputed *r* reduces *v*(ΔlnVR) substantially relative to post-only variance, we report full 95% CIs across *r* ∈ {0.50, 0.70, 0.85, 0.95}. We also computed ΔlnRR = ln(mean₁,post / mean₁,pre) − ln(mean₂,post / mean₂,pre) to verify mean hypertrophy differences in the same contrasts.

Five of 20 volume studies (3 within-subject, 2 mixed within/between-subject) and five of 26 RIR studies (all within-subject) included within-subject unilateral comparisons. For baseline-adjusted Δ ratios, cross-limb correlation of change scores is typically much smaller than raw anatomical size correlation, making *r*_limb = 0 a defensible primary specification alongside between-subject-only trials and cross-limb sensitivity across *r*_limb ∈ {0.00, 0.25, 0.50, 0.70} (rescaling both arm variances and shared-reference covariances consistently).

To quantify baseline-variance dilution on the appropriate scale, we translated the 95% CI upper bound *U* of ΔlnVR into the implied **excess** individual-response SD (% of baseline muscle size), √(SD_IR,high² − SD_IR,low²) = CV_pre · √(exp(2*U*) − 1) × 100%, using both overall and dimensionality-stratified median CV_pre (1D muscle thickness vs. 2D cross-sectional area / 3D volume). We also directly meta-analyzed change-score SD ratios (lnVR_Δ = ln(*s*_Δ,1 / *s*_Δ,2) + bias correction) on the subset of multi-arm studies reporting change-score SDs.

### 2.3 Statistical Synthesis, Secondary Models, and R Cross-Check
Contrasts were synthesized using correlated hierarchical effects (CHE) REML models (Pustejovsky & Tipton, 2022) with normal-theory plug-in shared-reference covariances for contrasts sharing a reference arm within a study–measure cluster, working correlation ρ = 0.6 across distinct measures within a study, CR2 sandwich standard errors, and Satterthwaite *df*. We report τ_total, *I*², and 95% prediction intervals alongside 95% CIs, and flag any test with Satterthwaite *df* < 4 as unreliable.

Because intercept-only contrasts average across heterogeneous dose differences, we fit through-the-origin dose-standardized regressions (forcing zero effect at Δdose = 0) per +10 sets/week and per −3 RIR. Because raw Δsets produced high leverage (*df* = 3.5–3.6 < 4) in Pelland, we also fit a through-the-origin log₂ dose-ratio model on log₂(dose_high / dose_low) (units: effect per doubling of weekly sets). We additionally ran continuous arm-level paired meta-regressions adjusted for duration and training status, and an explicit-dummy study–measure fixed-effects WLS regression of bias-corrected log post-training SD on log post-training mean, bias-corrected log pre-training SD, log pre-training mean, and dose on dose-varying studies only (*J* = 20 and *J* = 26), weighted by 2(*n* − 1) with CR2 standard errors.

For H1, we compared contrasts crossing ≥18 sets/week strictly against contrasts within ≤15 sets/week (excluding 2 contrasts with upper arm 15.5–16 sets and 5 contrasts with both arms ≥18 sets). For H2, to avoid excluding 0–1 vs. 2–5 RIR pairs when a study also had a >5 RIR reference arm, we extracted direct 0–1 vs. 2–5 RIR pairs within every study–measure cluster (modeled with working correlation ρ = 0.6 rather than shared-reference plug-in covariance). Additional sensitivity checks included extreme-arm contrasts (zero shared arms), a full minimum arm-size sweep (*n* ≥ 6, 8, 10, 11, 12, 13, 14 per arm), 1D thickness vs. 2D CSA / 3D volume subsets, baseline balance (using pre-training shared-reference covariances), uncoupled sample-size Egger regression on √(1/*n*₁ + 1/*n*₂) (Pustejovsky & Rodgers, 2019), working correlation ρ ∈ [0.0, 0.9], leave-one-study-out (LOSO) bounds, study-level forest summaries, and study-averaged univariate REML with Hartung–Knapp–Sidik–Jonkman (HKSJ) *t*-intervals.

All 10 primary CHE-REML + CR2 models, 5 additional CHE-REML + CR2 models (Pelland log₂ dose-ratio ΔlnVR/ΔlnCVR, Robinson H2 direct pairs, and Robinson *n* ≥ 12 ΔlnVR/ΔlnCVR), and both explicit-dummy fixed-effects CR2 regressions (using inverse-variance working weights) were independently cross-checked in R using `metafor::rma.mv` and `clubSandwich::coef_test(vcov = "CR2")`. Across all 15 REML+CR2 models, Python and R agreed to within 4.5 × 10⁻⁵ on point estimates, 4.1 × 10⁻⁵ on SEs, and < 0.001 on Satterthwaite *df* (and across all 4 FE-CR2 parameters to within 10⁻⁴ on estimates, 0.004 on SEs, and 0.07 on *df*), confirming identical numerical implementation of the working model, though not the correctness of working-covariance assumptions.

### 2.4 Revisions to the Initial Analysis Plan
Relative to the initial local plan (`docs/protocol.md`, drafted prior to running initial models; full revision history preserved in the repository git log), the following methodological revisions were made after reviewing initial outputs:

- **Contrast structure and primary outcomes:** Replaced all-pairs contrasts with non-redundant common-reference contrasts; elevated ΔlnVR and ΔlnCVR to co-primary on equal footing; and abandoned the initial ±0.0953 equivalence rule once baseline-variance dilution was quantified.
- **Sampling variance and inference:** Replaced the initial ρ_var = *r*² approximation for *v*(ΔlnCVR) with the paired-arm decomposition; upgraded from CR1 (*df* = *J* − *p*) to CR2 + Satterthwaite *df*; and adopted uniform pooled *r* (computed post-completeness filter) with exact *t*-quantiles for CI conversion.
- **Regression specifications:** Fit dose-standardized regressions through the origin (adding log₂ dose-ratio scaling for volume to resolve *df* < 4 leverage); used explicit study–measure fixed-effect dummies in the arm-based mean–variance regression; and omitted the arm-level quadratic (H1b, H2d), natural-spline, lnRR S-curve, and dose × trained interaction tests from the final analysis.
- **Additional diagnostics and verification:** Added direct change-score SD ratios (lnVR_Δ), excess SD_IR on the ΔlnVR scale, full sample-size sweeps, laboratory-clustering diagnostics, outcome-dimensionality checks, and independent R cross-checks across 15 REML+CR2 models and both FE models.

---

## 3. Results

### 3.1 Primary Variability Contrasts and Baseline-Variance Dilution
Within the same common-reference contrasts, higher weekly volume produced a 2.8-percentage-point larger relative gain (ΔlnRR = +0.028, *p* = 0.005), and closer proximity to failure showed a borderline 2.0-percentage-point larger gain (+0.020, 95% CI [+0.0004, +0.039], *p* = 0.046). Across all trials, neither programming variable detectably widened between-participant SD on either co-primary scale (ΔlnVR or ΔlnCVR; full estimates, heterogeneity τ_total, *I*², and 95% prediction intervals in Table 1 and Figure 1).

In Robinson et al. (2024), unadjusted post-training lnVR_post reached *p* = 0.047 (+0.135), alongside a pre-training baseline SD imbalance of lnVR_pre = +0.097 ([−0.003, +0.196], *p* = 0.056; lnCVR_pre = +0.070, *p* = 0.177); baseline adjustment reduced the estimate to ΔlnVR = +0.034 (*p* = 0.458). Pelland et al. (2025) was balanced at baseline (lnVR_pre = +0.016, *p* = 0.623; lnCVR_pre = +0.026, *p* = 0.310).

*Table 1. Co-primary within-study common-reference variability contrasts (CHE-REML with CR2 standard errors and Satterthwaite df, verified against R metafor and clubSandwich) and direct change-score SD ratios (lnVR_Δ).*

| Outcome Metric | Weekly Volume (Pelland; *J* = 20, *k* = 70) | Proximity to Failure (Robinson; *J* = 26, *k* = 75) |
| :--- | :--- | :--- |
| lnVR_post (unadjusted post SD ratio) | +0.040 [−0.047, +0.126], *df* = 16.3, *p* = 0.345; τ = 0.009, PI [−0.049, +0.129] | +0.135 [+0.002, +0.269], *df* = 22.8, *p* = 0.047; τ = 0.242, PI [−0.383, +0.654] |
| lnCVR_post (unadjusted post CV ratio) | +0.020 [−0.062, +0.102], *df* = 16.4, *p* = 0.609; τ = 0.000, PI [−0.062, +0.102] | +0.095 [−0.042, +0.232], *df* = 22.9, *p* = 0.163; τ = 0.226, PI [−0.391, +0.582] |
| **ΔlnVR (co-primary SD ratio)** | **+0.021 [−0.058, +0.101]**, *df* = 17.3, *p* = 0.577; τ = 0.173 (*I*² = 59.8%), PI [−0.352, +0.395] | **+0.034 [−0.059, +0.126]**, *df* = 22.8, *p* = 0.458; τ = 0.204 (*I*² = 52.2%), PI [−0.399, +0.466] |
| **ΔlnCVR (co-primary CV ratio)** | **−0.008 [−0.083, +0.067]**, *df* = 17.0, *p* = 0.822; τ = 0.162 (*I*² = 55.3%), PI [−0.357, +0.341] | **+0.020 [−0.067, +0.107]**, *df* = 22.2, *p* = 0.645; τ = 0.185 (*I*² = 46.1%), PI [−0.373, +0.412] |
| ΔlnRR (mean hypertrophy check) | +0.028 [+0.009, +0.046], *df* = 16.9, *p* = 0.005; τ = 0.039 (*I*² = 77.0%) | +0.020 [+0.0004, +0.039], *df* = 22.8, *p* = 0.046; τ = 0.041 (*I*² = 56.4%) |
| lnVR_Δ (direct change-score SD ratio) | +0.032 [−0.188, +0.251], *df* = 7.6, *p* = 0.744 (*J* = 9, *k* = 31) | −0.137 [−0.820, +0.545], *df* = 5.0, *p* = 0.626 (*J* = 6, *k* = 15) |

![Figure 1](../results/figures/fig1_primary_contrasts.png)
*Figure 1. Primary within-study high-dose vs. low-dose variability contrasts for weekly volume (A) and proximity to failure (B) using CR2 95% CIs.*

Median baseline CVs were 15.3% in Pelland (13.7% for 1D thickness; 18.5% for 2D CSA / 3D volume; 25.7% for fiber CSA) and 18.5% in Robinson (18.4% for 1D thickness; 18.8% for 2D CSA / 3D volume). On the ΔlnVR scale, the 95% CI upper bounds (+0.101 and +0.126) correspond to implied excess SD_IR bounds of 7.2% (volume) and 9.9% (proximity to failure) of baseline muscle size. By contrast, a practically meaningful excess SD_IR of 2–3% of baseline muscle size corresponds to ΔlnVR ≈ 0.008–0.019 in Pelland and 0.006–0.013 in Robinson—well inside our ±0.08–0.09 CI half-widths. Direct change-score SD ratios (lnVR_Δ) were likewise null but imprecise (*J* = 9 and *J* = 6).

Through-the-origin dose-standardized regressions on raw Δsets were inconclusive in Pelland due to low Satterthwaite *df* (per +10 sets/week: ΔlnVR = +0.032 [−0.034, +0.098], ΔlnCVR = −0.001 [−0.081, +0.080], *df* = 3.5–3.6 < 4). Scaling by log₂(dose_high / dose_low) resolved leverage (*df* = 9.2–9.5) and remained non-significant per doubling of weekly sets (ΔlnVR = +0.044 [−0.007, +0.095], *p* = 0.080; ΔlnCVR = +0.014 [−0.038, +0.066], *p* = 0.551); across full-sample contrast specifications, volume ΔlnVR point estimates leaned modestly positive (+0.012 to +0.044, all CIs crossing zero) while Figure 4 subgroup checks ranged from −0.012 to +0.090 (down to −0.027 at *n* ≥ 14) and ΔlnCVR centered on zero. For proximity to failure per −3 RIR, slopes were near zero (ΔlnVR = +0.010 [−0.033, +0.053], *df* = 5.1, *p* = 0.587; ΔlnCVR = −0.0003 [−0.043, +0.042], *p* = 0.984).

Continuous arm-level paired pre-to-post regressions adjusted for duration and training status were also null (volume per +10 sets/week across 34 studies: lnVR_paired = +0.006, *p* = 0.702; lnCVR_paired = −0.018, *p* = 0.266; proximity to failure per −3 RIR across 26 studies: lnVR_paired = +0.004, *p* = 0.816; lnCVR_paired = −0.010, *p* = 0.580). Explicit-dummy fixed-effects mean–variance regressions yielded null controlled direct dose slopes in both Pelland (−0.007 per +10 sets/week, [−0.077, +0.063], *p* = 0.811) and Robinson (−0.006 per −3 RIR, [−0.053, +0.040], *p* = 0.739), with imprecise within-cluster mean slopes (β_lnMean = +0.736 [−0.299, +1.771] and +1.361 [+0.323, +2.400]).

### 3.2 Domain Hypotheses (H1–H4), Sensitivity Checks, and Sample-Size Gradient
None of the four domain hypotheses were supported (Table 2; Figures 2–3). Comparing contrasts crossing ≥18 sets/week against those strictly within ≤15 sets/week (excluding 2 contrasts with upper arm 15.5–16 sets and 5 contrasts with both arms ≥18 sets) gave a difference of −0.065 ([−0.229, +0.098], *df* = 6.2, *p* = 0.368). Direct 0–1 vs. 2–5 RIR arm pairs (*J* = 8, *k* = 20) gave ΔlnCVR = +0.021 ([−0.169, +0.211], *df* = 5.6, *p* = 0.793). Trials confirmed ≥72 h post-session did not differ from other volume trials (*p* = 0.341), and training status did not moderate either volume (*p* = 0.066) or proximity to failure (*p* = 0.302).

*Table 2. Domain hypothesis tests (H1–H4) on ΔlnCVR using CR2 standard errors and Satterthwaite df.*

| Hypothesis | Test (ΔlnCVR) | Estimate [95% CI] | *df* | *p*-value | *J* (*k*) |
| :--- | :--- | :--- | :---: | :---: | :---: |
| H1 (Volume ≥18) | Crosses ≥18 sets/wk vs. ≤15 sets/wk (diff) | −0.065 [−0.229, +0.098] | 6.2 | 0.368 | 17 (63) |
| H2 (Fatigue zone) | Direct 0–1 RIR vs. 2–5 RIR pairs | +0.021 [−0.169, +0.211] | 5.6 | 0.793 | 8 (20) |
| H2 (Strict failure) | 0 RIR vs. >0 RIR | −0.063 [−0.194, +0.069] | 11.4 | 0.318 | 15 (36) |
| H2 (Stimulus zone) | ≤5 RIR vs. >5 RIR | −0.008 [−0.151, +0.134] | 13.5 | 0.901 | 16 (34) |
| H3 (Swelling ≥72 h) | Pelland ≥72 h vs. other (diff) | +0.084 [−0.100, +0.268] | 11.8 | 0.341 | 20 (70) |
| H4 (Volume status) | Pelland trained − untrained | −0.136 [−0.282, +0.010] | 16.0 | 0.066 | 20 (70) |
| H4 (RIR status) | Robinson trained − untrained | +0.094 [−0.091, +0.280] | 19.4 | 0.302 | 26 (75) |

![Figure 2](../results/figures/fig2_volume_dose_response.png)
*Figure 2. Arm-level weekly set volume vs. mean hypertrophy (A) and pre-to-post lnCVR (B).*

![Figure 3](../results/figures/fig3_rir_dose_response.png)
*Figure 3. Arm-level proximity to failure (RIR) vs. mean hypertrophy (A) and pre-to-post lnCVR (B).*

Weekly volume estimates remained null across every sensitivity specification, including extreme-arm contrasts, between-subject trials, *n* ≥ 8 through *n* ≥ 14 sweeps, 1D vs. 2D/3D imaging, unilateral *r*_limb ∈ [0.00, 0.70], working correlation ρ ∈ [0.0, 0.9], *r* ∈ [0.50, 0.95], LOSO bounds, study-averaged HKSJ models, and uncoupled Egger regression (Table 3; Figures 4–5).

Proximity-to-failure estimates were similarly null across design, imaging, *r*, and ρ checks, but showed a single sample-size-dependent gradient across the uncoupled Egger regression (slope −1.626, *df* = 5.3, *p* = 0.031) and the minimum arm-size threshold sweep. Specifically, estimates rose across the threshold sweep (monotonically on ΔlnVR) from *n* ≥ 6 (+0.042 / +0.025, *J* = 26, *df* = 22.5) and *n* ≥ 10 (+0.085 / +0.073, *J* = 18, *df* = 15.2, *p* = 0.067 / 0.087) to *n* ≥ 12 (+0.135 [+0.044, +0.226], *df* = 8.3, *p* = 0.009; ΔlnCVR = +0.106 [+0.015, +0.197], *p* = 0.028; *J* = 10, *k* = 34; ΔlnRR = +0.031, *p* = 0.006) and *n* ≥ 14 (+0.149, *df* = 4.3, *p* = 0.018; ΔlnCVR = +0.118, *p* = 0.050; *J* = 6). Within *n* ≥ 12, LOSO estimates remained positive (ΔlnVR: +0.110 to +0.149, *p* = 0.007–0.028; ΔlnCVR: +0.081 to +0.122, *p* = 0.016–0.076).

Per-study inspection (Figure 5B), however, revealed strong laboratory clustering: 4 of the 10 large trials (18 of 34 contrasts) originated from one velocity-loss research group (Pablo de Olavide University: Pareja-Blanco 2017, two Pareja-Blanco 2020 trials, and Rodiles-Guerrero 2022), which alone showed ΔlnVR = +0.230 ([+0.035, +0.425], *df* = 3.0) and ΔlnCVR = +0.190. Across the other 6 independent-lab large trials (*k* = 16, *df* = 4.5), estimates dropped to null (ΔlnVR = +0.074 [−0.049, +0.197], *p* = 0.175; ΔlnCVR = +0.051 [−0.081, +0.183], *p* = 0.357). Conversely, smaller Robinson trials (*n* < 12; *J* = 16, *k* = 41) averaged negative (ΔlnVR = −0.067, *p* = 0.336; ΔlnCVR = −0.071, *p* = 0.291), pulled down by extreme negative shifts in small arms.

*Table 3. Additional checks and sensitivity analyses across both ΔlnVR and ΔlnCVR.*

| Sensitivity / Additional Check | Weekly Volume (Pelland) | Proximity to Failure (Robinson) |
| :--- | :--- | :--- |
| Extreme-arm ΔlnVR / ΔlnCVR | +0.034 [−0.055, +0.122] / −0.001 [−0.083, +0.082] | +0.014 [−0.088, +0.116] / −0.007 [−0.104, +0.090] |
| Between-subject only ΔlnVR / ΔlnCVR | −0.005 [−0.102, +0.093] / −0.034 [−0.125, +0.056] | +0.043 [−0.073, +0.159] / +0.023 [−0.088, +0.135] |
| Arm *n* ≥ 8 only ΔlnVR / ΔlnCVR | +0.015 [−0.065, +0.095] / −0.013 [−0.088, +0.063] | +0.046 [−0.046, +0.137] / +0.032 [−0.055, +0.120] |
| Large trials (*n* ≥ 12) ΔlnVR / ΔlnCVR | −0.006 [−0.087, +0.076] / −0.031 [−0.100, +0.038] (*J*=10, *df*=8.2) | **+0.135 [+0.044, +0.226]** / **+0.106 [+0.015, +0.197]** (*J*=10, *df*=8.3) |
| Large trials (*n* ≥ 12), excl. UPO lab | N/A | +0.074 [−0.049, +0.197] / +0.051 [−0.081, +0.183] (*J*=6, *df*=4.5) |
| 1D Thickness vs. 2D CSA/3D Vol (ΔlnVR) | −0.012 [−0.133, +0.110] vs. +0.059 [−0.014, +0.133] | +0.059 [−0.108, +0.225] vs. +0.012 [−0.119, +0.144] |
| *r* ∈ [0.50, 0.95] full 95% CI range (ΔlnVR) | [−0.061, +0.085] to [−0.058, +0.103] | [−0.037, +0.144] to [−0.075, +0.117] |
| Working correlation ρ ∈ [0.0, 0.9] (ΔlnCVR) | Range: −0.008 to −0.006 | Range: +0.007 to +0.021 |
| Unilateral *r*_limb ∈ [0.00, 0.70] (ΔlnCVR) | Range: −0.008 to +0.002 | Range: +0.017 to +0.020 |
| Leave-one-study-out (LOSO) range (ΔlnCVR) | [−0.028, +0.012] | [+0.004, +0.046] |
| Study-averaged HKSJ ΔlnVR | +0.021 [−0.061, +0.102] (*df*=19, *p*=0.601) | +0.041 [−0.056, +0.137] (*df*=25, *p*=0.396) |
| Study-averaged HKSJ ΔlnCVR | −0.008 [−0.082, +0.067] (*df*=19, *p*=0.834) | +0.027 [−0.071, +0.124] (*df*=25, *p*=0.579) |
| Uncoupled Egger (intercept; slope) | −0.097; +0.223 (*df*=6.0, *p*=0.609) | +0.692; −1.626 (*df*=5.3, *p*=0.031) |

![Figure 4](../results/figures/fig4_sensitivity_analysis.png)
*Figure 4. Sensitivity analysis of baseline-adjusted ΔlnVR (open squares) and ΔlnCVR (filled circles) across design, sample-size, imaging-dimensionality, exposure, and pre–post correlation choices.*

![Figure 5](../results/figures/fig5_study_forest.png)
*Figure 5. Per-study baseline-adjusted ΔlnCVR (95% CI) sorted by study-level minimum arm sample size for weekly volume (A) and proximity to failure (B), highlighting the four Pablo de Olavide University (UPO) velocity-loss trials in Robinson et al. (2024). Note: Table 3 and Figure 4 filter at the contrast level (both arms n ≥ 12), which additionally includes 2 of Aube (2022)'s 4 contrasts (J = 10).*

---

## 4. Discussion

Across 46 multi-arm resistance training trials from two open datasets, higher weekly set volume increased mean hypertrophy without statistically detectable widening of between-participant SD across primary common-reference contrasts, extreme-arm contrasts, between-subject trials, sample-size sweeps (*n* ≥ 8 to *n* ≥ 14), log₂ dose-ratio regressions, and explicit-dummy fixed-effects regressions.

The central interpretive limitation for both datasets is low statistical sensitivity of cross-sectional SD ratios to moderate response heterogeneity. Because baseline between-participant CVs average 15–19%, a meaningful excess individual-response SD of 2–3% of baseline muscle size shifts ΔlnVR by only ~0.006–0.019—far smaller than our ±0.08–0.09 confidence interval half-widths. Consequently, the volume data rule out only large excess response SDs (≥7.2% of baseline size) and cannot establish that true dose-dependent heterogeneity is zero. Direct change-score SD ratios (lnVR_Δ) avoid baseline-size dilution but were available in only 9 volume studies and 6 RIR studies, yielding wide CIs; moreover, because observed change-score variance equals true response variance plus twice the measurement error variance (SD_Δ² = SD_IR² + 2·TE²), typical error attenuates lnVR_Δ toward zero.

For proximity to failure, the evidence is inconclusive rather than a clean null. Although the overall pooled estimates were near zero, both the uncoupled Egger slope and the minimum arm-size sweep reflect a single sample-size gradient in which larger trials (*n* ≥ 12) show positive widening (+0.135 on ΔlnVR, equivalent to ~10% excess SD_IR) while smaller trials (*n* < 12) average negative (−0.067 on ΔlnVR; −0.071 on ΔlnCVR). Per-study inspection indicates that this gradient is heavily concentrated in four velocity-loss trials from a single laboratory (18 of 34 contrasts in *n* ≥ 12); across the remaining six independent-lab large trials, estimates are non-significant (+0.074 on ΔlnVR, *p* = 0.175; +0.051 on ΔlnCVR, *p* = 0.357). Whether velocity-loss protocols genuinely amplify inter-individual spread or reflect laboratory-specific protocol or sampling features requires independent, adequately powered replication.

Two additional constraints apply to both datasets. First, group-level SD ratios cannot detect crossover or rank-order differences in which one individual grows more with high dose and another grows equally more with low dose; separating individual dose-response slopes from uniform effects requires replicated within-participant unilateral or crossover trials (Robinson et al., 2025). Second, total heterogeneity was moderate (τ_total = 0.16–0.20, predominantly within-study; 95% prediction intervals spanning roughly ±0.35 to ±0.43), so individual protocols may still exhibit non-trivial variance shifts around the average. Finally, the baseline balance audit in Robinson et al. (2024)—where an unadjusted post-training lnVR_post of +0.135 (*p* = 0.047) coincided with a +0.097 pre-training SD imbalance (*p* = 0.056) and attenuated after baseline adjustment using imputed *r* (ΔlnVR = +0.034, *p* = 0.458)—illustrates that post-training SD comparisons alone can mislead in small-sample exercise trials.

### 4.1 Conclusions
Current multi-arm trial data provide no evidence that higher weekly set volumes widen between-participant hypertrophy variability, ruling out large excess response SDs (≥7.2% of baseline muscle size) while remaining underpowered for modest 2–5% individual differences or rank-order swaps. Evidence for proximity to failure is inconclusive because larger-trial widening is concentrated in four velocity-loss cohorts from a single laboratory alongside negative small-trial outliers. Resolving whether modest dose-dependent response heterogeneity exists will require future trials to routinely report change-score SDs and typical measurement error, alongside independent, adequately powered replicated within-participant designs.

---

## 5. Declarations, Data, and Code Availability

**Data and Code Availability:** Raw data were sourced from the public OSF repositories of Pelland et al. (2025; https://osf.io/6z3xu/) and Robinson et al. (2024; https://osf.io/7knsj/). Because those repositories carry unspecified licenses, raw spreadsheets are not redistributed verbatim; the companion repository (https://github.com/efebekir/hypertrophy-dose-variability) provides a fetch script (`scripts/fetch_data.py`), the initial analysis plan (`docs/protocol.md`), the primary Python analysis script (`scripts/run_analysis.py`), additional checks (`scripts/additional_checks.py`), the independent R `metafor` + `clubSandwich` cross-check (`scripts/crosscheck_r.R`), figure generation for all five figures (`scripts/make_figures.py`), and unit tests (`scripts/verify_stats.py`).

**Ethics Approval:** Not applicable; this study is a secondary analysis of publicly available, de-identified group-level summary statistics from published trials.

**Funding:** No funding was received for this work.

**Conflicts of Interest:** The author declares no competing interests.

**AI Assistance Disclosure:** Generative AI was used in an assistive capacity during this project via Google Antigravity (Gemini models, December 2026), including separate sessions used for independent code and manuscript auditing. Specifically, AI tools assisted with literature metadata retrieval, Python and R statistical scripting, figure and PDF generation, and prose editing. The author defined the research scope and domain hypotheses (H1–H4), understands and verified all statistical analyses (including independent verification of 15 REML+CR2 models and both fixed-effects models in R `metafor` and `clubSandwich` alongside automated unit tests), and reviewed and takes full responsibility for the content, accuracy, and interpretation of the entire manuscript.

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
