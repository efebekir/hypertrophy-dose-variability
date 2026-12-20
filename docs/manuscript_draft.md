# Higher Resistance Training Volume and Closer Proximity to Failure Do Not Widen Inter-Individual Hypertrophy Variability: A Meta-Analysis of Variation Across 46 Multi-Arm Trials

**Efe Bekir Şenkardeş**  
*Independent Researcher — efebekirsen@gmail.com — ORCID: 0009-0005-5885-7271*  
*Preprint draft — Pre-specified protocol, analysis code, and reproducibility scripts available in the companion repository.*

---

## Abstract

**Background:** Coaches and exercise scientists routinely invoke wide inter-individual differences in volume tolerance and proximity-to-failure responsiveness when programming resistance training. Prior meta-analyses of variation compared resistance training against non-training controls and found minimal additive response heterogeneity, but whether higher weekly set volumes or training closer to momentary muscular failure widen inter-individual hypertrophy variability remains untested.

**Methods:** Following a pre-specified protocol, we re-analyzed raw group means, standard deviations (SDs), and sample sizes from two open datasets: Pelland et al. (2025) for weekly set volume (20 multi-arm hypertrophy studies; 70 non-redundant common-reference contrasts; 200 active arms across 34 studies) and Robinson et al. (2024) for proximity to failure (26 multi-arm studies; 75 common-reference contrasts; 140 arms; 46 unique multi-arm trials total). Primary outcomes were within-study post-training log variability ratios (lnVR_post), log coefficient of variation ratios (lnCVR_post), and baseline-adjusted differences (ΔlnVR, ΔlnCVR), synthesized via correlated hierarchical effects REML models with exact shared-reference sampling covariances, Bell–McCaffrey CR2 sandwich standard errors, and Satterthwaite degrees of freedom (*df*). To account for baseline-variance dilution in cross-sectional SDs, we translated 95% confidence interval (CI) upper bounds into implied maximum individual-response SDs (SD_IR) and directly meta-analyzed change-score SD ratios (lnVR_Δ) where available. We also tested four pre-specified physiological hypotheses alongside arm-based mean–variance regressions and robustness checks.

**Results:** Higher weekly volume increased mean hypertrophy by 2.8% (ΔlnRR = +0.028, 95% CI [+0.009, +0.047], *df* = 16.4, *p* = 0.0062) and closer proximity to failure increased mean hypertrophy by 2.0% (ΔlnRR = +0.020, [+0.0004, +0.039], *df* = 22.8, *p* = 0.0457). Neither programming variable widened relative variability. Baseline-adjusted ΔlnCVR was −0.009 ([−0.082, +0.065], *df* = 17.6, *p* = 0.808, τ = 0.142, *I*² = 37.3%, 95% prediction interval [−0.316, +0.298]) for weekly volume and +0.020 ([−0.067, +0.107], *df* = 22.2, *p* = 0.645, τ = 0.185, *I*² = 46.1%, 95% PI [−0.373, +0.412]) for proximity to failure. Given median baseline CVs of 15.3% and 18.5%, these upper CI bounds correspond to maximum implied SD_IR values of 5.7% and 9.0% of baseline muscle size, respectively. Direct change-score SD ratios were likewise null but imprecise (volume: lnVR_Δ = +0.125, [−0.161, +0.411], *J* = 12; proximity to failure: −0.137, [−0.820, +0.545], *J* = 6). Arm-based mean–variance regressions confirmed null dose slopes (*p* = 0.811 and *p* = 0.739). None of the four pre-specified hypotheses were supported under CR2 inference (all *p* ≥ 0.065). Results held across extreme-arm contrasts, between-subject trials, whole-muscle imaging, unilateral limb-correlation adjustments, and study-averaged Hartung–Knapp models.

**Conclusions:** Across 46 multi-arm trials, higher weekly volume and closer proximity to failure increase average muscle growth without detectable widening of marginal inter-individual variability. Because cross-sectional post-training SDs are diluted by baseline anatomical variance, current trial data rule out large asymmetric divergence at higher doses (especially for volume) but remain compatible with modest individual-response heterogeneity or symmetric rank-order swaps, which require replicated within-participant designs.

---

## 1. Introduction

Program design for muscle hypertrophy leans heavily on the assumption that individuals diverge sharply in how they tolerate high weekly set volumes or training close to momentary muscular failure. When a training trial reports muscle growth ranging from 0% to 20% across participants, that spread is often treated as direct evidence of "high responders" and "low responders." Yet observed spread in a single training arm mixes true inter-individual differences with measurement error and random within-subject biological fluctuation (Atkinson & Batterham, 2015).

Meta-analysis of variation separates true response heterogeneity from noise by comparing group SDs across randomized arms using the log variability ratio (lnVR) and the log coefficient of variation ratio (lnCVR), which accounts for mean–variance scaling (Nakagawa et al., 2015; Senior et al., 2020). Applying these estimators to resistance training trials, Steele et al. (2023) and a subsequent large-scale synthesis (Steele, 2026) compared trained groups against non-training controls and found little evidence for meaningful additive response heterogeneity in muscle hypertrophy.

Those syntheses answered whether resistance training *in general* widens variability relative to doing nothing, not whether *programming dose* does. Two open-data meta-regressions have recently mapped mean hypertrophy dose-response curves for weekly set volume (Pelland et al., 2025) and proximity to failure indexed by repetitions in reserve (RIR; Robinson et al., 2024). Both modeled mean outcomes, leaving dose-dependent response variability untested.

We used both open datasets to test two primary questions: (1) do higher weekly set volumes increase inter-individual hypertrophy variability relative to lower volumes, and (2) does training closer to failure (lower RIR) increase inter-individual hypertrophy variability relative to stopping further from failure? Prior to computing any variance ratios, we specified four domain-informed hypotheses:

- **H1 (High-volume threshold):** Variability remains flat or slightly compressed across low-to-moderate volumes (≤15 sets/week) and widens above a recovery threshold of ≥18 sets/week.
- **H2 (Fatigue vs. stimulus zones in RIR):** Mean growth follows a diminishing-returns curve that flattens near 0–5 RIR, whereas fatigue rises steeply near failure; consequently, variability widens specifically in the high-fatigue zone (0–1 RIR vs. 2–5 RIR).
- **H3 (Acute swelling confounder):** Trials scanning muscles <72 h after the final training session exhibit inflated variability relative to trials confirmed ≥72 h post-session due to variable post-exercise edema.
- **H4 (Training status moderation):** Dose-dependent variability widening is larger in trained than untrained lifters, because untrained lifters achieve a larger fraction of their short-term growth ceiling even under suboptimal programming.

---

## 2. Methods

### 2.1 Protocol and Open Data Sources
Primary research questions, eligibility rules, hypotheses (H1–H4), and sensitivity analyses were specified in a local pre-analysis protocol before any variance ratios were computed; because the protocol was not timestamped in a third-party registry, we refer to it as a pre-specified protocol rather than a preregistration and document all methodological upgrades transparently in Section 2.4. Data were downloaded directly from the public Open Science Framework (OSF) repositories of Pelland et al. (2025; `osf.io/6z3xu`) and Robinson et al. (2024; `osf.io/7knsj`).

We restricted both datasets to hypertrophy outcomes with complete positive raw sample size (*n* > 2), pre- and post-training means, and pre- and post-training SDs (recovering SD from SE × √*n* where needed). In Pelland et al. (2025), 11 rows with zero fractional weekly sets were verified as non-training control arms and excluded from active dose contrasts, leaving 200 active rows across 34 studies. Of these, 20 studies (52 study–measure clusters; median arm *n* = 11, range 7–35) contained at least two arms differing in fractional weekly sets. In Robinson et al. (2024), all 140 hypertrophy rows across 26 studies (59 study–measure clusters; median arm *n* = 11, range 3–32) were complete and varied in average RIR. Although one trial (*Lasevicius 2019*) appeared in both full datasets, it was volume-equated in Pelland et al. and did not enter the 20 multi-arm volume studies; the primary contrast analyses therefore comprise 46 unique multi-arm trials. Zero duplicate arm rows existed within any study–measure cluster.

### 2.2 Effect Sizes, Non-Redundant Contrasts, and Sampling Variances
To avoid algebraic redundancy and sign-reversed shared-arm correlations that arise from all-pairs contrast generation in multi-arm trials, we constructed non-redundant common-reference contrasts within each study–measure cluster. The single lowest-dose arm (lowest fractional weekly sets in Pelland; highest average RIR in Robinson; ties broken by largest *n*, then smallest group ID) served as the common reference arm (Arm 2), and each higher-dose arm (Arm 1) was contrasted against it. This yielded *k* = 70 contrasts across *J* = 20 volume studies (median |Δ sets/week| = 6.0, range 1.4–36.0) and *k* = 75 contrasts across *J* = 26 RIR studies (median |Δ RIR| = 3.81, range 0.50–21.0). Positive values indicate greater variability in the higher-dose or closer-to-failure arm.

Following Nakagawa et al. (2015) and Senior et al. (2020), we computed small-sample bias-corrected post-training log variability ratios and log coefficient of variation ratios:

lnVR_post = ln(*s*₁,post / *s*₂,post) + 1/[2(*n*₁ − 1)] − 1/[2(*n*₂ − 1)]

lnCVR_post = ln(CV₁,post / CV₂,post) + 1/[2(*n*₁ − 1)] − 1/[2(*n*₂ − 1)]

where CV = *s* / mean, with independent-arm sampling variances *v*(lnVR_post) = 1/[2(*n*₁ − 1)] + 1/[2(*n*₂ − 1)] and *v*(lnCVR_post) = CV₁,post²/*n*₁ + 1/[2(*n*₁ − 1)] + CV₂,post²/*n*₂ + 1/[2(*n*₂ − 1)].

Because small-sample randomization can leave baseline SD imbalances between arms, our primary estimands were the baseline-adjusted differences ΔlnVR = lnVR_post − lnVR_pre and ΔlnCVR = lnCVR_post − lnCVR_pre. Because ΔlnCVR equals the difference between each arm's paired pre-to-post lnCVR, we propagated pre–post correlation *r* directly through each arm's paired variance:

*v*(ΔlnVR) = (1 − *r*²)/(*n*₁ − 1) + (1 − *r*²)/(*n*₂ − 1)

*v*(ΔlnCVR) = (CV₁,pre² + CV₁,post² − 2*r*·CV₁,pre·CV₁,post)/*n*₁ + (1 − *r*²)/(*n*₁ − 1) + (CV₂,pre² + CV₂,post² − 2*r*·CV₂,pre·CV₂,post)/*n*₂ + (1 − *r*²)/(*n*₂ − 1)

Empirical pre–post correlations were back-calculated from rows reporting change-score SDs (or convertible SEs, *t*-values, or CIs converted via exact 2·*t*₀.₉₇₅,*n*−₁ quantiles) and summarized by the *n*-weighted median (*r* = 0.904 in Pelland; *r* = 0.892 in Robinson). We used this uniform pooled *r* as primary so noisy small-*n* row correlations near 0.99 would not receive extreme inverse-variance weights, and evaluated Winsorized row-specific *r* (*r* ∈ [0, 0.95]) plus *r* ∈ {0.50, 0.70, 0.85, 0.95} in sensitivity analyses. As a manipulation check that higher doses increased mean hypertrophy in the same contrasts, we also computed ΔlnRR = ln(mean₁,post / mean₁,pre) − ln(mean₂,post / mean₂,pre).

Five of 20 volume studies and five of 26 RIR studies used within-subject unilateral designs, in which limbs are correlated across participants. Independent-arm formulas overstate sampling variance for unilateral studies (downweighting them in REML); we therefore evaluated unilateral cross-limb correlation sensitivity across *r*_limb ∈ {0.00, 0.50, 0.70, 0.85, 0.90} alongside between-subject-only and extreme-arm (zero shared arms) co-primary specifications.

Because cross-sectional post-training SDs are dominated by baseline anatomical differences (median CV_pre = 15.3% in Pelland and 18.5% in Robinson), a ±10% ΔlnCVR equivalence bound (|ΔlnCVR| = ln(1.10) ≈ 0.0953; Lakens et al., 2018) corresponds to a large individual-response SD (SD_IR ≈ 7.0–8.5% of baseline muscle size). We therefore translated each 95% CI upper bound *U* into its implied maximum SD_IR (% of baseline muscle size) assuming baseline–response independence, SD_IR,max = CV_pre · √(exp(2*U*) − 1) × 100%, and directly meta-analyzed change-score SD ratios (lnVR_Δ = ln(*s*_Δ,1 / *s*_Δ,2) + bias correction) on the subset of multi-arm studies reporting change-score SDs.

### 2.3 Statistical Synthesis, Hypotheses, and Robustness Checks
We synthesized contrasts using a correlated hierarchical effects (CHE) REML model (Pustejovsky & Tipton, 2022) with exact analytical shared-reference sampling covariances for contrasts sharing a reference arm within the same study–measure cluster, working correlation ρ = 0.6 across distinct measures within a study, multi-start optimization with fallback (verifying convergence on every model), Bell–McCaffrey CR2 sandwich standard errors, and exact Satterthwaite *df*. We report τ_total = √(τ²_study + τ²_within), *I*², and 95% prediction intervals alongside 95% CIs.

To estimate the empirical mean–variance scaling exponent rather than fixing it at 1, we fit a within-cluster fixed-effects weighted least-squares regression of bias-corrected log post-training SD on log post-training mean, bias-corrected log pre-training SD, log pre-training mean, and dose, restricted strictly to dose-varying clusters (*J* = 20 in Pelland; *J* = 26 in Robinson), weighted by 2(*n* − 1) with CR2 standard errors and Satterthwaite *df*.

We also ran contrast-level dose-difference regressions (per +10 sets/week and per −3 RIR), continuous arm-level paired meta-regressions adjusted for study duration and training status across all active arms, and pre-specified tests of H1–H4 (using CR2 + Satterthwaite *df* throughout). Post-hoc robustness checks evaluated: baseline arm balance (lnVR_pre, lnCVR_pre); uncoupled small-study asymmetry regressing ΔlnCVR on sample-size precision √(1/*n*₁ + 1/*n*₂) (Pustejovsky & Rodgers, 2019); working correlation ρ ∈ [0.0, 0.9]; unilateral *r*_limb ∈ [0.0, 0.9]; leave-one-study-out (LOSO) influence bounds; and study-averaged univariate REML with Hartung–Knapp–Sidik–Jonkman (HKSJ) *t*-intervals using exact conservative inverse-variance-weighted study variances. All formulas, CR2/Satterthwaite calculations, and output checks were verified with an automated test suite.

### 2.4 Protocol Deviations
Five methodological upgrades were made relative to the initial local protocol: (1) replacing all-pairs contrasts with non-redundant common-reference contrasts and exact shared-reference covariances; (2) upgrading from CR1 (*df* = *J* − *p*) to CR2 + Satterthwaite *df*; (3) using the exact paired-arm decomposition for *v*(ΔlnCVR) with uniform pooled *r* and exact *t*-quantiles for CI conversion; (4) absorbing study–measure fixed effects in the arm-based mean–variance regression on dose-varying studies only (dropping between-study covariates absorbed by fixed effects); and (5) adding implied SD_IR bounds and direct lnVR_Δ analysis to address baseline-variance dilution.

---

## 3. Results

### 3.1 Mean Hypertrophy Check and Primary Variability Contrasts
Within the exact same common-reference contrasts, higher weekly volume increased mean hypertrophy by 2.8% (ΔlnRR = +0.028, 95% CI [+0.009, +0.047], *df* = 16.4, *p* = 0.0062, *J* = 20, *k* = 70) and closer proximity to failure increased mean hypertrophy by 2.0% (ΔlnRR = +0.020, [+0.0004, +0.039], *df* = 22.8, *p* = 0.0457, *J* = 26, *k* = 75).

Neither programming variable widened relative hypertrophy variability (Table 1; Figure 1). For weekly volume, baseline-adjusted ΔlnCVR was −0.009 ([−0.082, +0.065], *df* = 17.6, *p* = 0.808, τ = 0.142, *I*² = 37.3%, 95% PI [−0.316, +0.298]), and baseline-adjusted ΔlnVR was +0.019 ([−0.058, +0.097], *df* = 17.6, *p* = 0.605). For proximity to failure, baseline-adjusted ΔlnCVR was +0.020 ([−0.067, +0.107], *df* = 22.2, *p* = 0.645, τ = 0.185, *I*² = 46.1%, 95% PI [−0.373, +0.412]), and ΔlnVR was +0.034 ([−0.059, +0.126], *df* = 22.8, *p* = 0.458).

In Robinson et al. (2024), unadjusted post-training lnVR_post reached nominal significance (+0.135, [+0.002, +0.269], *df* = 22.8, *p* = 0.047). However, the baseline balance audit showed a pre-training imbalance of lnVR_pre = +0.097 ([−0.003, +0.196], *df* = 21.7, *p* = 0.056) and lnCVR_pre = +0.070 ([−0.034, +0.174], *df* = 21.4, *p* = 0.175); once adjusted for baseline, the post-only difference disappeared (ΔlnVR = +0.034, *p* = 0.458). Pelland et al. (2025) was balanced at baseline (lnVR_pre = +0.016, *p* = 0.623; lnCVR_pre = +0.026, *p* = 0.312).

| Outcome Metric | Weekly Volume (Pelland; *J* = 20, *k* = 70) | Proximity to Failure (Robinson; *J* = 26, *k* = 75) |
| :--- | :--- | :--- |
| lnVR_post (unadjusted post SD ratio) | +0.040 [−0.047, +0.126], *df* = 16.3, *p* = 0.345; τ = 0.009, 95% PI [−0.049, +0.129] | +0.135 [+0.002, +0.269], *df* = 22.8, *p* = 0.047; τ = 0.242, 95% PI [−0.383, +0.654] |
| lnCVR_post (unadjusted post CV ratio) | +0.020 [−0.062, +0.102], *df* = 16.4, *p* = 0.610; τ = 0.000, 95% PI [−0.062, +0.102] | +0.095 [−0.042, +0.232], *df* = 22.9, *p* = 0.163; τ = 0.226, 95% PI [−0.391, +0.582] |
| ΔlnVR (baseline-adjusted SD ratio) | +0.019 [−0.058, +0.097], *df* = 17.6, *p* = 0.605; τ = 0.147 (*I*² = 40.2%), PI [−0.300, +0.339] | +0.034 [−0.059, +0.126], *df* = 22.8, *p* = 0.458; τ = 0.204 (*I*² = 52.2%), PI [−0.399, +0.466] |
| **ΔlnCVR (primary CV ratio)** | **−0.009 [−0.082, +0.065]**, *df* = 17.6, *p* = 0.808; τ = 0.142 (*I*² = 37.3%), PI [−0.316, +0.298] | **+0.020 [−0.067, +0.107]**, *df* = 22.2, *p* = 0.645; τ = 0.185 (*I*² = 46.1%), PI [−0.373, +0.412] |
| ΔlnRR (mean hypertrophy check) | **+0.028 [+0.009, +0.047]**, *df* = 16.4, *p* = 0.0062; τ = 0.037 (*I*² = 65.9%) | **+0.020 [+0.0004, +0.039]**, *df* = 22.8, *p* = 0.0457; τ = 0.041 (*I*² = 56.4%) |
| lnVR_Δ (direct change-score SD ratio) | +0.125 [−0.161, +0.411], *df* = 10.9, *p* = 0.355 (*J* = 12, *k* = 40) | −0.137 [−0.820, +0.545], *df* = 5.0, *p* = 0.626 (*J* = 6, *k* = 15) |

*Table 1. Primary within-study common-reference variability contrasts (CHE-REML with exact shared-reference covariance, CR2 standard errors, and Satterthwaite df) and direct change-score SD ratios (lnVR_Δ).*

![Figure 1](../results/figures/fig1_primary_contrasts.png)
*Figure 1. Primary within-study high-dose vs. low-dose variability contrasts for weekly volume (A) and proximity to failure (B) using CR2 95% CIs. The shaded band marks the ±10% CV ratio reference range (|ΔlnCVR| ≤ 0.0953).*

Given median baseline CVs of 15.3% (Pelland) and 18.5% (Robinson), the 95% CI upper bounds on ΔlnCVR (+0.065 and +0.107) correspond to implied maximum SD_IR values of 5.7% and 9.0% of baseline muscle size, respectively. Direct change-score SD ratios (lnVR_Δ), which are not diluted by baseline muscle size, showed no widening in either Pelland (+0.125, [−0.161, +0.411], *p* = 0.355, *J* = 12) or Robinson (−0.137, [−0.820, +0.545], *p* = 0.626, *J* = 6), though precision was low due to sparse reporting of change-score SDs.

Arm-based within-cluster fixed-effects mean–variance regressions on dose-varying studies confirmed null dose slopes while yielding empirical mean–variance scaling exponents consistent with Taylor-law proportionality (β ≈ 1): in Pelland (*J* = 20), β_lnMean = +0.736 ([−0.299, +1.771], *df* = 5.2) and β_dose = −0.007 per +10 sets/week ([−0.077, +0.063], *df* = 6.8, *p* = 0.811); in Robinson (*J* = 26), β_lnMean = +1.361 ([+0.323, +2.400], *df* = 8.8) and β_dose = −0.007 per −3 RIR ([−0.053, +0.040], *df* = 5.3, *p* = 0.739).

Contrast-level dose-difference regressions were likewise null (volume: +0.011 per +10 sets/week, [−0.198, +0.220], *df* = 2.0, *p* = 0.841; proximity to failure: −0.016 per −3 RIR, [−0.068, +0.036], *df* = 3.4, *p* = 0.419), as were full-sample continuous arm-level regressions of paired lnCVR adjusted for study duration and training status (volume: −0.017 per +10 sets/week, [−0.051, +0.016], *df* = 6.9, *p* = 0.263, *J* = 34; proximity to failure: −0.010 per −3 RIR, [−0.050, +0.030], *df* = 7.5, *p* = 0.580, *J* = 26).

### 3.2 Pre-Specified Domain Hypotheses (H1–H4)
None of the four pre-specified directional hypotheses were supported under CR2 inference (Table 2; Figures 2–3). Contrasts crossing ≥18 sets/week showed a slight negative point estimate (ΔlnCVR = −0.065, [−0.171, +0.040], *df* = 5.3, *p* = 0.174, *J* = 7), with no difference relative to lower-volume contrasts (−0.029, *p* = 0.699) and a null arm-level quadratic volume term (+0.017, *p* = 0.178). In Robinson, mean hypertrophy displayed the expected diminishing-returns curve toward 0–2 RIR (Figure 3A), but variability did not widen in the 0–1 vs. 2–5 RIR fatigue zone (−0.001, [−0.215, +0.213], *df* = 5.0, *p* = 0.990, *J* = 7), under strict 0 RIR failure (−0.063, *p* = 0.318), or in the arm-level quadratic RIR term (−0.031, *p* = 0.255).

For H3, Pelland trials confirmed ≥72 h post-session (+0.047, [−0.129, +0.224], *J* = 8) did not differ from trials scanned <72 h (−0.052, [−0.192, +0.088], *J* = 8) or trials with unreported scan timing (−0.008, *J* = 4; combined difference *p* = 0.353). For H4, training status did not moderate proximity-to-failure variability (*p* = 0.302; dose × trained interaction *p* = 0.765). In weekly volume trials, trained lifters showed a non-significant trend in the opposite direction of our prediction (trained: −0.079, [−0.202, +0.044], *J* = 9; untrained: +0.053, [−0.043, +0.150], *J* = 11; difference −0.135, [−0.279, +0.009], *df* = 16.4, *p* = 0.065; dose × trained interaction *p* = 0.136).

| Hypothesis | Test (ΔlnCVR) | Estimate [95% CI] | *df* | *p*-value | *J* (*k*) |
| :--- | :--- | :--- | :---: | :---: | :---: |
| H1 (Volume ≥18) | Crosses ≥18 sets/wk (high ≥ 18, low < 18) | −0.065 [−0.171, +0.040] | 5.3 | 0.174 | 7 (20) |
| H1 (Ref ≤15) | Strictly within ≤15 sets/wk | +0.028 [−0.074, +0.129] | 12.4 | 0.567 | 15 (43) |
| H2 (Fatigue zone) | 0–1 RIR vs. 2–5 RIR | −0.001 [−0.215, +0.213] | 5.0 | 0.990 | 7 (17) |
| H2 (Strict failure) | 0 RIR vs. >0 RIR | −0.063 [−0.194, +0.069] | 11.4 | 0.318 | 15 (36) |
| H2 (Stimulus zone) | ≤5 RIR vs. >5 RIR | −0.008 [−0.151, +0.134] | 13.5 | 0.901 | 16 (34) |
| H3 (Swelling ≥72 h) | Pelland ≥72 h vs. other (difference) | +0.079 [−0.099, +0.258] | 12.5 | 0.353 | 20 (70) |
| H4 (Volume status) | Pelland trained − untrained | −0.135 [−0.279, +0.009] | 16.4 | 0.065 | 20 (70) |
| H4 (RIR status) | Robinson trained − untrained | +0.094 [−0.091, +0.280] | 19.4 | 0.302 | 26 (75) |

*Table 2. Pre-specified domain hypothesis tests (H1–H4) on baseline-adjusted ΔlnCVR using CR2 standard errors and Satterthwaite df.*

![Figure 2](../results/figures/fig2_volume_dose_response.png)
*Figure 2. Arm-level weekly set volume vs. mean hypertrophy (A) and pre-to-post variability shift lnCVR (B), with pre-specified low (≤5), moderate (6–15), and high-volume (≥18 sets/wk) zones.*

![Figure 3](../results/figures/fig3_rir_dose_response.png)
*Figure 3. Arm-level proximity to failure (RIR) vs. mean hypertrophy (A) and pre-to-post variability shift lnCVR (B), highlighting the 0–1 RIR fatigue zone vs. 2–5 RIR and >5 RIR.*

### 3.3 Sensitivity Analyses and Post-Hoc Robustness Checks
Primary estimates were stable across all pre-specified sensitivity specifications (Figure 4) and post-hoc robustness checks (Table 3). Eliminating shared arms via extreme-arm contrasts, restricting to between-subject parallel trials or whole-muscle imaging, adjusting unilateral variances across *r*_limb ∈ [0.00, 0.90], varying working correlation ρ ∈ [0.0, 0.9], or collapsing to one study-averaged observation per trial with HKSJ *t*-intervals all yielded near-zero point estimates (−0.009 to +0.021 for volume; −0.001 to +0.027 for proximity to failure). Uncoupled sample-size Egger regression showed no asymmetry in Pelland (*p* = 0.578) and a modest negative slope in Robinson (−1.626, *df* = 5.3, *p* = 0.031), indicating that smaller RIR trials tended to report slightly narrower relative variability closer to failure.

| Robustness Check (ΔlnCVR) | Weekly Volume (Pelland) | Proximity to Failure (Robinson) |
| :--- | :--- | :--- |
| Extreme-arm only (zero shared arms) | −0.001 [−0.080, +0.078], *df* = 17.3, *p* = 0.978 (*J*=20, *k*=52) | −0.007 [−0.104, +0.091], *df* = 20.6, *p* = 0.887 (*J*=26, *k*=59) |
| Study-averaged REML + HKSJ | −0.009 [−0.089, +0.071], *df* = 19, *p* = 0.814 (*J*=20) | +0.027 [−0.071, +0.124], *df* = 25, *p* = 0.579 (*J*=26) |
| Unilateral *r*_limb ∈ [0.00, 0.90] | Range: −0.009 to +0.021 | Range: +0.014 to +0.020 |
| Working correlation ρ ∈ [0.0, 0.9] | Range: −0.010 to −0.004 | Range: +0.014 to +0.022 |
| Leave-one-study-out (LOSO) range | [−0.029, +0.011] | [+0.004, +0.046] |
| Uncoupled Egger slope (sample-size precision) | +0.228 [−0.742, +1.198], *df* = 5.3, *p* = 0.578 | −1.626 [−3.042, −0.210], *df* = 5.3, *p* = 0.031 |

*Table 3. Post-hoc reviewer-proofing robustness checks on baseline-adjusted ΔlnCVR.*

![Figure 4](../results/figures/fig4_sensitivity_multiverse.png)
*Figure 4. Mini-multiverse sensitivity analysis of baseline-adjusted ΔlnCVR across pre-specified design, imaging, exposure, training-status, and pre–post correlation choices.*

---

## 4. Discussion

Across 46 multi-arm resistance training trials, higher weekly set volumes and closer proximity to failure increased average muscle hypertrophy by 2.0–2.8% without detectable widening of marginal inter-individual variability. Baseline-adjusted ΔlnCVR sat within ±0.02 of zero for both variables, and arm-based mean–variance regressions yielded null dose slopes alongside empirical scaling exponents straddling 1. These results extend prior resistance-training-versus-control variance syntheses (Steele et al., 2023; Steele, 2026) to the two primary programming variables used to titrate hypertrophy stimulus.

Short study durations (6–14 weeks; median 8–10 weeks) and isolated muscle-group protocols likely explain why neither high weekly volumes (≥18 sets/week) nor near-failure training (0–1 RIR) widened response spread. In supervised, single-muscle trials of healthy volunteers, systemic fatigue and connective-tissue strain rarely accumulate to the point where a subset of participants regress while others continue adapting. Whether multi-month, high-volume, whole-body programs generate asymmetric maladaptation or overreaching in free-living lifters cannot be determined from these short-term trials.

Under CR2 inference, the training-status moderation test in volume trials was non-significant (*p* = 0.065; trained-only study-averaged HKSJ *p* = 0.226) and ran opposite to our pre-specified direction. If a weak narrowing of relative variability at higher volume in trained lifters exists at all, one plausible hypothesis is pre-study habitual-volume mismatch: trained lifters assigned to low-volume arms may partially detrain if their habitual volume was much higher, inflating low-volume spread relative to high-volume arms. Among the four trained studies reporting habitual weekly sets, *Bickel 2011* (habitual 27 sets/week; assigned to 3 vs. 9 sets; ΔlnCVR = −0.167) and Aube et al. (2022; habitual 13.5 sets/week; 12 vs. 24 sets; −0.108) were negative, whereas *Enes 2023* (habitual 15.6 sets/week; 21.1 vs. 33.6 sets; −0.019) and *Brigatto 2022* (habitual 42 sets/week; 12 vs. 32 sets; +0.007) were near zero. Given the non-significant overall interaction and small sample (*J* = 9 trained studies), this pattern remains strictly exploratory.

Three limitations govern interpretation. First, cross-sectional post-training SDs are diluted by large baseline anatomical differences (median CV_pre = 15.3–18.5%). Consequently, although our weekly-volume 95% CI ([−0.082, +0.065]) rules out large divergence (implied SD_IR ≤ 5.7% of baseline muscle size), Robinson's wider CI ([−0.067, +0.107]) cannot rule out practically meaningful response heterogeneity (implied SD_IR up to 9.0%), and direct change-score SD ratios (lnVR_Δ) were underpowered (*J* = 12 and *J* = 6). Second, marginal variance ratios cannot detect symmetric rank-order swaps in which one lifter responds better to high volume and another responds equally better to low volume; isolating true treatment-by-subject interactions requires replicated within-participant unilateral or crossover designs (Robinson et al., 2025). Third, heterogeneity across studies was moderate (τ = 0.14–0.19; 95% prediction intervals spanning roughly ±0.35), indicating that individual protocols can still exhibit non-trivial variance shifts even when the average dose effect is near zero.

Methodologically, our baseline balance audit shows why post-training SDs alone can mislead in small-sample exercise trials: in Robinson et al. (2024), an unadjusted post-training lnVR_post of +0.135 (*p* = 0.047) was driven largely by a +0.097 pre-training SD imbalance between arms and vanished after baseline adjustment (ΔlnVR = +0.034, *p* = 0.458), and the negative uncoupled Egger slope (−1.626, *df* = 5.3, *p* = 0.031) runs opposite to small-study bias inflating variability widening. Future meta-analyses of variation in resistance training should report baseline-adjusted ΔlnVR and ΔlnCVR alongside arm-based mean–variance regressions and direct change-score SD ratios whenever available.

---

## 5. Data, Code, and Transparency

All raw data were sourced from the public OSF repositories of Pelland et al. (2025; `https://osf.io/6z3xu/`) and Robinson et al. (2024; `https://osf.io/7knsj/`). Because those OSF repositories carry unspecified licenses, raw spreadsheets are not redistributed verbatim; instead, the companion repository provides a reproducible fetch script (`scripts/fetch_data.py`), the pre-specified protocol (`docs/protocol.md`), the primary CR2/Satterthwaite analysis script (`scripts/run_analysis.py`), post-hoc robustness checks (`scripts/reviewer_checks.py`), figure generation (`scripts/make_figures.py`), and an automated mathematical verification suite (`scripts/verify_stats.py`).

**AI Assistance Disclosure:** An AI coding and writing assistant was used to assist with literature metadata retrieval, Python statistical scripting, figure and PDF generation, and prose editing. The author defined the research scope and pre-specified physiological hypotheses (H1–H4), reviewed all analytical outputs and automated mathematical verification checks, and takes full responsibility for the integrity and interpretation of the work.

---

## References

- Atkinson, G., & Batterham, A. M. (2015). True and false interindividual differences in the physiological response to an intervention. *Experimental Physiology*, 100(6), 577–588. https://doi.org/10.1113/ep085070
- Aube, D., Wadhi, T., Rauch, J., Anand, A., Barakat, C., Pearson, J., Bradshaw, J., Zazzo, S., Ugrinowitsch, C., & De Souza, E. O. (2022). Progressive resistance training volume: Effects on muscle thickness, mass, and strength adaptations in resistance-trained individuals. *Journal of Strength and Conditioning Research*, 36(3), 600–607. https://doi.org/10.1519/jsc.0000000000003524
- Lakens, D., Scheel, A. M., & Isager, P. M. (2018). Equivalence testing for psychological research: A tutorial. *Advances in Methods and Practices in Psychological Science*, 1(2), 259–269. https://doi.org/10.1177/2515245918770963
- Nakagawa, S., Poulin, R., Mengersen, K., Reinhold, K., Engqvist, L., Lagisz, M., & Senior, A. M. (2015). Meta-analysis of variation: Ecological and evolutionary applications and beyond. *Methods in Ecology and Evolution*, 6(2), 143–152. https://doi.org/10.1111/2041-210x.12309
- Pelland, J. C., Remmert, J. F., Robinson, Z. P., Hinson, S. R., & Zourdos, M. C. (2025). The resistance training dose response: Meta-regressions exploring the effects of weekly volume and frequency on muscle hypertrophy and strength gains. *Sports Medicine*, 56, 481–505. https://doi.org/10.1007/s40279-025-02344-w
- Pustejovsky, J. E., & Rodgers, M. A. (2019). Testing for funnel plot asymmetry of standardized mean differences. *Research Synthesis Methods*, 10(1), 57–71. https://doi.org/10.1002/jrsm.1332
- Pustejovsky, J. E., & Tipton, E. (2022). Meta-analysis with robust variance estimation: Expanding the range of working models. *Prevention Science*, 23(3), 425–438. https://doi.org/10.1007/s11121-021-01246-3
- Robinson, Z. P., Pelland, J. C., Remmert, J. F., Refalo, M. C., Jukić, I., Steele, J., & Zourdos, M. C. (2024). Exploring the dose–response relationship between estimated resistance training proximity to failure, strength gain, and muscle hypertrophy: A series of meta-regressions. *Sports Medicine*, 54(9), 2209–2231. https://doi.org/10.1007/s40279-024-02069-2
- Robinson, Z. P., Steele, J., Helms, E. R., Trexler, E. T., Hall, M. E., Huang, C.-J., et al. (2025). The effect of resistance training volume on individual-level skeletal muscle adaptations: A novel replicated within-participant unilateral trial. *bioRxiv*. https://doi.org/10.1101/2025.07.24.666533
- Senior, A. M., Viechtbauer, W., & Nakagawa, S. (2020). Revisiting and expanding the meta-analysis of variation: The log coefficient of variation ratio. *Research Synthesis Methods*, 11(4), 553–567. https://doi.org/10.1002/jrsm.1423
- Steele, J. (2026). Little evidence for meaningful additive intervention effect heterogeneity of resistance training upon strength and hypertrophy: Evidence from causal inference and meta-analytic variance comparisons in a large dataset of randomised controlled trials. *SportRxiv*. https://doi.org/10.51224/sportrxiv.783
- Steele, J., Fisher, J. P., Smith, D., Schoenfeld, B. J., Yang, Y., & Nakagawa, S. (2023). Meta-analysis of variation in sport and exercise science: Examples of application within resistance training research. *Journal of Sports Sciences*, 41(17), 1617–1634. https://doi.org/10.1080/02640414.2023.2286748
