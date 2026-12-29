# Weekly Resistance Training Volume Does Not Detectably Widen Hypertrophy Variability, Whereas Proximity-to-Failure Evidence Is Inconclusive: A Secondary Meta-Analysis of Variation Across Two Open Datasets

**Efe Bekir Şenkardeş**  
*Independent Researcher — efebekirsen@gmail.com — ORCID: 0009-0005-5885-7271*  
*Preprint (Version 2) — This manuscript has not been peer reviewed.*

**Author Agreement:** The author agrees to the sharing of this preprint on SportRχiv.  
**Please cite as:** Şenkardeş, E. B. (2026). Weekly Resistance Training Volume Does Not Detectably Widen Hypertrophy Variability, Whereas Proximity-to-Failure Evidence Is Inconclusive: A Secondary Meta-Analysis of Variation Across Two Open Datasets (Version 2). *SportRχiv*. https://doi.org/10.51224/SportRxiv.1240  
**Keywords:** resistance training, muscle hypertrophy, meta-analysis of variation, weekly set volume, proximity to failure, inter-individual variability

---

## Abstract

**Background:** Meta-analyses comparing resistance training against non-training controls report minimal additive response heterogeneity in muscle hypertrophy, but whether higher weekly set volumes or training closer to failure widen between-participant variability remains untested.

**Methods:** We performed a secondary meta-analysis of variation using raw means, standard deviations (SDs), and sample sizes from 45 analysis clusters across 44 unique papers: Pelland et al. (2026) for weekly set volume (19 papers; 70 within-stratum contrasts) and Robinson et al. (2024) for proximity to failure (26 trial entries across 25 papers; 77 within-stratum contrasts, retaining tied lowest-dose references). Co-primary outcomes were baseline-adjusted within-study log variability ratios (ΔlnVR) and log coefficient of variation ratios (ΔlnCVR), synthesized via correlated hierarchical effects REML models with arm-decomposed coherent sampling covariances, symmetric Bell–McCaffrey CR2 standard errors, and Satterthwaite degrees of freedom (*df*), independently verified across 34 REML+CR2 and two fixed-effects CR2 models in R (*metafor* and *clubSandwich*).

**Results:** Higher weekly volume increased mean hypertrophy (+2.8%, *p* = 0.007), as did closer proximity to failure (+2.1%, *p* = 0.016). Weekly volume did not detectably widen variability (ΔlnVR = +0.032 [−0.059, +0.123], *p* = 0.475; ΔlnCVR = +0.004 [−0.086, +0.093], *p* = 0.934) and remained null across all domain hypotheses (H1–H4) and sensitivity checks, including conditional ANCOVA and larger arms (*n* ≥ 12). Proximity to failure was likewise null overall (ΔlnVR = +0.021 [−0.077, +0.119], *p* = 0.662; ΔlnCVR = +0.005 [−0.092, +0.101], *p* = 0.916) and across H1–H4, but larger arms (*n* ≥ 12, *J* = 10) yielded positive estimates (ΔlnVR = +0.129 [+0.033, +0.225], *p* = 0.015; ΔlnCVR = +0.103 [+0.008, +0.198], *p* = 0.037) concentrated in four set-equated velocity-loss trials from one laboratory. Under uniform three-level laboratory clustering (*J* = 4 labs), this subset fell below *df* = 4 and became non-significant (ΔlnVR = +0.125 [−0.083, +0.332], *df* = 2.8, *p* = 0.146; ΔlnCVR = +0.100 [−0.096, +0.297], *df* = 2.7, *p* = 0.191).

**Conclusions:** Current multi-arm trials show no detectable widening of hypertrophy variability from higher weekly volume, though baseline anatomical variance limits sensitivity to modest excess individual-response SDs (2–3% of baseline size; upper bound 8.6% overall). Evidence for proximity to failure is inconclusive and requires independent, adequately powered replication.

---

## 1. Introduction

Interest in individualized resistance training prescription often rests on the observation that muscle hypertrophy varies widely across participants within a training arm, yet single-arm spread combines true inter-individual response differences with measurement error and random within-subject biological fluctuation (Atkinson & Batterham, 2015; Steele et al., 2023). Meta-analysis of variation separates response heterogeneity from noise by comparing group SDs across randomized arms using the log variability ratio (lnVR) and the log coefficient of variation ratio (lnCVR), which adjusts for proportional mean–variance scaling under a Gaussian approximation (Nakagawa et al., 2015; Senior et al., 2020). Applying these estimators to resistance training trials, Steele et al. (2023) and a subsequent synthesis (Steele, 2026) compared trained groups against non-training controls and found little evidence for meaningful additive response heterogeneity in muscle hypertrophy.

Those syntheses evaluated training versus non-training controls rather than differences in training dose. Two open-data meta-regressions have mapped mean hypertrophy dose–response relationships for weekly set volume (Pelland et al., 2026) and proximity to failure indexed by repetitions in reserve (RIR; Robinson et al., 2024), leaving dose-dependent variability untested.

We conducted a secondary meta-analysis of variation on both open datasets to test whether (1) higher weekly set volumes or (2) closer proximity to failure widen between-participant hypertrophy variability. Prior to initial modeling, we drafted four domain-motivated hypotheses: (H1) variability widens above a high-volume threshold (≥18 sets/week) relative to low-to-moderate volumes (≤15 sets/week); (H2) variability widens specifically in the near-failure zone (0–1 RIR vs. 2–5 RIR); (H3) trials scanning muscles <72 h post-session show inflated variability relative to trials confirmed ≥72 h post-session; and (H4) dose-dependent widening is larger in trained than untrained lifters. Because several estimators were revised after methodological review, we treat this as a revised analysis plan rather than a third-party preregistration (Section 2.4).

---

## 2. Methods

### 2.1 Open Data Sources and Eligibility
Raw group summary data were obtained from the Open Science Framework (OSF) repositories of Pelland et al. (2026; `osf.io/6z3xu`) and Robinson et al. (2024; `osf.io/7knsj`). We did not perform an independent literature search or risk-of-bias assessment; this study is a secondary re-analysis of those extracted datasets.

Both datasets were restricted to hypertrophy outcomes with complete positive raw sample size (*n* > 2), pre- and post-training means, and pre- and post-training SDs (recovering SD from SE × √*n* where needed). In Pelland et al. (2026), 10 complete rows with zero fractional weekly sets were non-training controls and were excluded prior to correlation estimation and active dose contrasts, leaving 200 active rows across 34 entries; 20 entries—19 unique papers after merging Longo (2022)'s two rest-interval cohorts from one 28-participant split-leg study into a single mixed-design cluster—contained at least two arms differing in fractional weekly sets within the same stratum (median arm *n* = 11, range 7–35 across all active arms). In Robinson et al. (2024), all 140 hypertrophy rows across 26 trial entries (25 unique papers; Pareja-Blanco 2020 contributes separate squat and bench-press trials) were complete and varied in average RIR (median arm *n* = 11, range 3–32). Programmatic verification across normalized author strings, years, and same-year fuzzy matching confirmed zero cross-dataset overlap (note that Pelland's Lasevicius 2019 frequency trial is distinct from Robinson's Lasevicius 2019 load-by-failure trial). Together, the two datasets comprise 45 analysis clusters across 44 unique papers. Full study characteristics, strata, laboratory groupings, design flags, and protocol notes are provided in Supplementary Table S1.

### 2.2 Within-Stratum Contrasts, Data Quality Filtering, and Effect Sizes
To prevent confounding dose comparisons with orthogonal experimental factors in factorial trials, we audited all 45 clusters across sex, relative load, rest interval, frequency, and design, constructing non-redundant common-reference contrasts strictly within each study–outcome–stratum cluster. Rissanen (2022) was stratified by sex to eliminate cross-sex comparisons (~40% baseline CSA gap); Lasevicius (2019) and Nóbrega (2017) were stratified by relative load (80% vs. 30% 1RM), omitting Nóbrega's two 30% 1RM arms because both carried an identical upstream average RIR (0.0) and retaining the verified 80% 1RM within-subject contrast (0.0 vs. 0.5 RIR, *n* = 14/14); Longo (2022) was merged into one mixed-design cluster stratified by rest interval (3.0 vs. 1.5 min); and Evangelista (2021)'s volume-equated frequency trial (2× vs. 4×/week) contributed one contrast differing by four fractional indirect triceps sets (28 vs. 32 sets/week).

Within each stratum, the lowest-dose arm (lowest fractional weekly sets in Pelland; highest average RIR in Robinson; ties broken by largest *n*, then smallest group identifier) served as Arm 2, and each higher-dose arm served as Arm 1. Tied lowest-dose reference arms (Da Silva 2018, 5 contrasts; Sampson & Groeller 2015, 1 contrast) were retained by pairing each additional tied low-dose arm against the single highest-dose arm, forming a full-rank spanning tree whose shared-arm covariance is captured by the coherent sampling matrix below. This yielded *k* = 70 contrasts across *J* = 19 volume papers (median |Δ sets/week| = 6.0, range 1.4–36.0) and *k* = 77 contrasts across *J* = 26 RIR trial entries (median |Δ RIR| = 4.30, range 0.50–21.0). Positive values indicate wider variability in the higher-dose or closer-to-failure arm.

Following Nakagawa et al. (2015) and Senior et al. (2020), small-sample bias-corrected post-training log variability ratios and log coefficient of variation ratios were computed as:

> lnVR_post = ln(*s*₁,post / *s*₂,post) + 1/[2(*n*₁ − 1)] − 1/[2(*n*₂ − 1)] (1)
> lnCVR_post = ln(CV₁,post / CV₂,post) + 1/[2(*n*₁ − 1)] − 1/[2(*n*₂ − 1)] (2)

where CV = *s* / mean, with independent-arm variances *v*(lnVR_post) = 1/[2(*n*₁ − 1)] + 1/[2(*n*₂ − 1)] and *v*(lnCVR_post) = CV₁,post²/*n*₁ + 1/[2(*n*₁ − 1)] + CV₂,post²/*n*₂ + 1/[2(*n*₂ − 1)].

Baseline-adjusted ΔlnVR = lnVR_post − lnVR_pre and ΔlnCVR = lnCVR_post − lnCVR_pre served as co-primary outcomes on equal footing, alongside conditional ANCOVA models (lnVR_post ~ 1 + lnVR_pre and lnCVR_post ~ 1 + lnCVR_pre) using conditional sampling covariance (1 − *r*⁴)**S**_post to evaluate unit-slope baseline adjustment and estimate effective pre–post correlation *r*_eff = √β_pre (noting potential errors-in-variables attenuation from sampling error in lnVR_pre; omitted for lnCVR). Under mean–SD independence (Nakagawa et al., 2015; Senior et al., 2020):

> *v*(ΔlnVR) = (1 − *r*²)/(*n*₁ − 1) + (1 − *r*²)/(*n*₂ − 1) (3)
> *v*(ΔlnCVR) = (CV₁,pre² + CV₁,post² − 2*r*·CV₁,pre·CV₁,post)/*n*₁ + (1 − *r*²)/(*n*₁ − 1) + (CV₂,pre² + CV₂,post² − 2*r*·CV₂,pre·CV₂,post)/*n*₂ + (1 − *r*²)/(*n*₂ − 1) (4)

Before estimating empirical pre–post correlations or direct change-score SD ratios (lnVR_Δ), upstream change scores were filtered uniformly for (i) scale consistency between reported change means and post − pre differences (removing Nóbrega 2017's % vs. cm² mismatch, Lim 2019's swapped Type 2 change means, and Van Vossel 2023 group 1's sign-flipped Type II change mean) and (ii) strict interior correlation bounds 0 < *r*_i < 0.995 (removing Lacerda 2019's *r*_i = 1.0, Martorelli 2017 group 20's *r*_i = −0.893, Amirthalingam 2016 Biceps MT's *r*_i = −0.538, and Correa 2022 / Brigatto 2022 boundary values). On clean active rows, empirical *n*-weighted median *r* was 0.941 in Pelland (*n*_valid = 80; identical to *r* = 0.941 using directly reported change SDs alone, *n* = 65; study-balanced median 0.916) and 0.902 in Robinson (*n*_valid = 14; study-balanced median 0.918, noting Martorelli 2017 contributed substantial *n*-weight). Relative to *v*(lnVR_post), these single imputed *r* values shrink *v*(ΔlnVR) by 4.35× in Pelland and 2.69× in Robinson (8.7× and 5.4× relative to *r* = 0). Because any arm with true *r*_i < *r*_emp transfers unmodeled sampling error into REML τ², we also evaluated modality-stratified *r*, winsorized row-level *r* (clipped to [0.0, 0.95]), and a full grid *r* ∈ {0.50, 0.70, 0.85, 0.95}. Outcome dimensionality was mapped explicitly with no silent fallback (classifying muscle circumference and unlabeled single-site pectoralis ultrasound as 1D thickness). Mean hypertrophy differences were quantified as ΔlnRR = ln(mean₁,post / mean₁,pre) − ln(mean₂,post / mean₂,pre) and converted to percent differences via exp(ΔlnRR) − 1.

Cross-limb rescaling (*r*_limb ∈ {0.00, 0.25, 0.50, 0.70}) used exact variance factors (1 − *r*_limb²) for SD terms and −2*r*_limb·CV₁·CV₂/√(*n*₁*n*₂) for mean terms, applied strictly to verified equal-*n* contralateral-limb pairs within the same stratum (4 contrasts in Pelland: Longo 2022 within rest cohorts, Sooneste 2013, Hammarström 2020; 8 contrasts in Robinson: Lasevicius 2019 within load strata, Andersen 2021, Nóbrega 2017 within 80% 1RM, Santanielo 2020, Lacerda 2019), and never to between-subject pairs in mixed or >2-arm trials (Barcelos 2018; Mitchell 2012; Van Vossel 2023). Primary models set *r*_limb = 0 (note that marginal SD ratios discard within-person pairing; baseline balance is also verified on between-subject trials alone).

To quantify baseline-variance dilution, the 95% CI upper bound *U* of ΔlnVR was translated into implied **excess** individual-response SD (% of baseline muscle size), √(SD_IR,high² − SD_IR,low²) = CV_pre · √(exp(2*U*) − 1) × 100%, using median baseline CV_pre from included multi-arm studies (overall and stratified by imaging dimensionality). Concretely, for a muscle with baseline mean 100 and SD = 16 (CV_pre = 16%), adding an independent 3-unit response SD raises post SD only from 16.0 to 16.3. This conversion assumes zero baseline-to-change covariance, zero low-dose response variance, and additive scaling.

### 2.3 Statistical Synthesis, Secondary Models, and R Cross-Check
Contrasts were synthesized using correlated hierarchical effects (CHE) REML models (Pustejovsky & Tipton, 2022) with an exact arm-decomposed coherent sampling covariance matrix **S** inside each study block (handling shared-reference, shared-high, opposite-role, and cross-measure pairs while guaranteeing strict positive-definiteness across ρ ∈ [0, 0.9] without clamping; minimum eigenvalue ≥ 9.59 × 10⁻⁴ in Pelland and ≥ 1.14 × 10⁻³ in Robinson at ρ = 0.9). Inference used the symmetric Bell–McCaffrey / Pustejovsky–Tipton CR2 adjustment with Satterthwaite *df*. We report τ_total, marginal diagonal-*v* *I*², and 95% prediction intervals (intercept-only models only), flagging any test with *df* < 4 as unreliable.

Secondary models included through-the-origin dose-standardized regressions (per +10 sets/week, per doubling of weekly sets, and per −3 RIR); arm-level paired continuous regressions and bucket summaries (Figures 2–3) blocking sampling covariance strictly by unique training arm; and explicit-dummy study–measure–stratum fixed-effects (FE) WLS regressions of bias-corrected log post SD on log post mean, bias-corrected log pre SD, log pre mean, and dose (56 parameters on 122 arms in Pelland; 65 parameters on 138 arms in Robinson; diagonal weights 2[*n* − 1], with sensitivity excluding Robinson 2022's *n* = 3 arm). Domain hypotheses (H1–H4) were evaluated symmetrically on ΔlnVR and ΔlnCVR; H2 direct near-failure comparisons used non-redundant spanning trees within each stratum for both 0–1 vs. 2–5 RIR (excluding 17 arms with 1.0 < RIR < 2.0) and 0–2 vs. >2–5 RIR.

Additional sensitivities included extreme-arm contrasts, minimum arm-size sweeps (*n* ≥ 6 to *n* ≥ 14), imaging dimensionality, Pelland direct sets, unweighted total sets, strict volume-only trials, excluding Bickel (2011), H3 separating confirmed <72 h/48–120 h from unreported timing, Robinson set-equated, rep-equated, and excluding alternative set structures (cluster, rest-redistribution, rest-pause), baseline balance, uncoupled sample-size Egger regression (Pustejovsky & Rodgers, 2019; also excluding *n* = 3 and excluding UPO), working correlation ρ ∈ [0.0, 0.9], *r*_limb ∈ [0.00, 0.70], leave-one-study-out (LOSO) bounds, a uniform three-level laboratory-clustered CHE-REML+CR2 model across all Robinson trials (*J*_lab = 17 overall; *J*_lab = 4 in *n* ≥ 12, grouping senior-author/institutional clusters as detailed in Table S1), study-level forest summaries (Figure 5), and truncated Hartung–Knapp–Sidik–Jonkman (HKSJ) REML (both using conservative Borenstein *r* = 1.0 within-study aggregation).

All 34 CHE-REML+CR2 models (10 primary, 2 log₂ dose-ratio, 4 H2 direct spanning-tree, 2 Robinson *n* ≥ 12, 8 conditional ANCOVA, 4 uniform three-level lab-clustered, and 4 arm-clustered continuous regressions) and both FE-CR2 models matched independent R verification (*metafor* and *clubSandwich*) to within 5.3 × 10⁻⁶ on point estimates, 1.2 × 10⁻⁶ on SEs, and 0.001 on Satterthwaite *df* with zero warnings.

### 2.4 Revisions to the Initial Analysis Plan
Relative to the initial local plan (preserved in the repository history; note its Section 3 lists superseded v1 all-pairs counts), we transitioned to non-redundant within-stratum contrasts (retaining tied lowest-dose references), merged Longo (2022), filtered upstream change-score anomalies, applied exact cross-limb covariance only to verified contralateral pairs, and adopted coherent arm-decomposed **S**, symmetric CR2 + Satterthwaite *df*, active-arm/modality-stratified *r*, conditional ANCOVA, uniform three-level lab clustering, dimensionality-stratified excess SD_IR bounds, symmetric ΔlnVR/ΔlnCVR reporting, and expanded R verification.

---

## 3. Results

### 3.1 Primary Variability Contrasts, Conditional ANCOVA, and Baseline-Variance Dilution
Within the same within-stratum contrasts, higher weekly volume increased mean hypertrophy by 2.8% (exp(ΔlnRR) − 1, ΔlnRR = +0.027 [+0.009, +0.046], *p* = 0.007), and closer proximity to failure increased mean hypertrophy by 2.1% (ΔlnRR = +0.021 [+0.004, +0.037], *p* = 0.016). Across all trials, neither programming variable detectably widened between-participant SD on either co-primary scale (Table 1; Figure 1).

In Robinson et al. (2024), unadjusted post-training lnVR_post was borderline (Δ = +0.132 [−0.004, +0.268], *p* = 0.056), accompanied by a baseline SD imbalance of lnVR_pre = +0.101 ([−0.006, +0.207], *p* = 0.063; lnCVR_pre = +0.092 [−0.009, +0.192], *p* = 0.073; between-subject only: lnVR_pre = +0.116, *p* = 0.078). Baseline adjustment attenuated the estimate to ΔlnVR = +0.021 (*p* = 0.662), and conditional ANCOVA yielded null intercepts for both lnVR_post and lnCVR_post (Table 1). Pelland et al. (2026) was balanced at baseline (lnVR_pre = −0.003, *p* = 0.943; lnCVR_pre = +0.011, *p* = 0.714) and remained null under conditional ANCOVA (Table 1). Notably, Pelland's ANCOVA slope implies *r*_eff = 0.788 (attenuated by baseline sampling error), below the imputed *r* = 0.941; accordingly, REML τ_total jumped from 0.036 (*I*² = 1.0%) at *r* = 0.50 to 0.195 (*I*² = 68.9%) at *r* = 0.95 (Table 3). Direct change-score SD ratios (lnVR_Δ) remained null in Pelland (*J* = 8, *k* = 29), while Robinson retained only *J* = 3 valid trials (*k* = 7, *df* = 1.7)—too few for reliable synthesis.

*Table 1. Co-primary within-stratum variability contrasts (coherent-S CHE-REML, symmetric CR2 SEs, Satterthwaite df), conditional ANCOVA using (1 − r⁴)S_post, and direct change-score SD ratios (lnVR_Δ). Because imputed r shrinks sampling variance substantially, τ_total and PIs reflect sensitivity to r rather than pure protocol heterogeneity (see Table 3).*

| Outcome Metric | Weekly Volume (Pelland; *J* = 19, *k* = 70) | Proximity to Failure (Robinson; *J* = 26, *k* = 77) |
| :--- | :--- | :--- |
| lnVR_post (unadjusted) | +0.052 [−0.048, +0.153], *df* = 15.0, *p* = 0.284; τ = 0.093 (*I*² = 8.9%) | +0.132 [−0.004, +0.268], *df* = 22.6, *p* = 0.056; τ = 0.250 (*I*² = 40.5%) |
| lnCVR_post (unadjusted) | +0.041 [−0.067, +0.148], *df* = 14.8, *p* = 0.432; τ = 0.093 (*I*² = 8.4%) | +0.108 [−0.024, +0.240], *df* = 22.2, *p* = 0.105; τ = 0.213 (*I*² = 31.4%) |
| **ΔlnVR (co-primary)** | **+0.032 [−0.059, +0.123]**, *df* = 17.4, *p* = 0.475; τ = 0.189 (*I*² = 63.8%), PI [−0.377, +0.440] | **+0.021 [−0.077, +0.119]**, *df* = 22.8, *p* = 0.662; τ = 0.235 (*I*² = 61.6%), PI [−0.474, +0.516] |
| **ΔlnCVR (co-primary)** | **+0.004 [−0.086, +0.093]**, *df* = 17.3, *p* = 0.934; τ = 0.181 (*I*² = 60.7%), PI [−0.387, +0.395] | **+0.005 [−0.092, +0.101]**, *df* = 22.8, *p* = 0.916; τ = 0.221 (*I*² = 57.7%), PI [−0.462, +0.472] |
| ANCOVA lnVR_post (icpt; β_pre) | +0.030 [−0.061, +0.121], *p* = 0.491; β_pre = 0.622 [0.418, 0.825] (*r*_eff = 0.788) | +0.052 [−0.058, +0.163], *p* = 0.337; β_pre = 0.693 [0.261, 1.126] (*r*_eff = 0.833) |
| ANCOVA lnCVR_post (icpt; β_pre) | +0.008 [−0.084, +0.100], *p* = 0.857; β_pre = 0.629 [0.429, 0.829] | +0.036 [−0.068, +0.140], *p* = 0.483; β_pre = 0.669 [0.278, 1.060] |
| ΔlnRR (mean check) | +0.027 [+0.009, +0.046], *df* = 16.3, *p* = 0.007; τ = 0.038 (*I*² = 76.1%) | +0.021 [+0.004, +0.037], *df* = 20.4, *p* = 0.016; τ = 0.036 (*I*² = 53.4%) |
| lnVR_Δ (direct change SD) | +0.005 [−0.245, +0.256], *df* = 6.8, *p* = 0.961 (*J* = 8, *k* = 29) | +0.265 [−0.718, +1.248], *df* = 1.7 (< 4), *p* = 0.324 (*J* = 3, *k* = 7; too sparse) |

![Figure 1](../results/figures/fig1_primary_contrasts.png)
*Figure 1. Primary within-stratum high-dose vs. low-dose variability contrasts for weekly volume (A) and proximity to failure (B) using coherent-S CHE-REML and symmetric CR2 95% CIs.*

Median baseline CVs among included multi-arm studies were 16.3% in Pelland (14.0% for 1D thickness; 18.9% for 2D/3D; 15.3% across all 34 active entries) and 18.5% in Robinson (18.4% for 1D; 18.8% for 2D/3D). On the ΔlnVR scale, overall upper bounds (+0.123 and +0.119) correspond to implied excess SD_IR bounds of 8.6% (volume) and 9.6% (proximity to failure) of baseline size—roughly comparable to typical 6–14-week mean hypertrophy (~6–8%). Stratified by dimensionality, Pelland bounds are 7.4% (1D) and 9.9% (2D/3D) using overall *U* (7.8% and 10.6% using subset *U*), while Robinson bounds are 9.6% (1D) and 9.8% (2D/3D) using overall *U* (13.4% and 10.8% using subset *U*). A modest 2–3% excess SD_IR shifts ΔlnVR by only 0.008–0.017 (Pelland) and 0.006–0.013 (Robinson).

Through-the-origin raw Δsets regressions were unreliable in Pelland (*df* = 3.4 < 4; per +10 sets/week: ΔlnVR = +0.036 [−0.021, +0.092], ΔlnCVR = +0.005 [−0.066, +0.075]). Log₂ dose-ratio scaling resolved leverage (*df* = 10.0) and remained non-significant per doubling (ΔlnVR = +0.055 [−0.005, +0.116], *p* = 0.070; ΔlnCVR = +0.027 [−0.038, +0.091], *p* = 0.381). For proximity to failure per −3 RIR, slopes were near zero (ΔlnVR = +0.010 [−0.034, +0.054], *df* = 5.4, *p* = 0.600; ΔlnCVR = 0.000 [−0.045, +0.044], *p* = 0.986).

Continuous arm-clustered regressions adjusted for duration and training status were null (volume per +10 sets/week: lnVR_paired = −0.002 [−0.047, +0.042], *p* = 0.904; lnCVR_paired = −0.024 [−0.068, +0.021], *p* = 0.256; proximity to failure per −3 RIR: lnVR_paired = +0.011 [−0.026, +0.048], *p* = 0.516; lnCVR_paired = −0.004 [−0.044, +0.037], *p* = 0.839). Fixed-effects mean–variance regressions yielded null direct dose slopes in Pelland (−0.007 per +10 sets/week [−0.077, +0.063], *p* = 0.811; β_lnMean = +0.736 [−0.302, +1.774], *p* = 0.129) and Robinson (−0.004 per −3 RIR [−0.051, +0.042], *p* = 0.818; β_lnMean = +1.374 [+0.332, +2.415], *p* = 0.016; excluding the *n* = 3 arm: β_dose = 0.000, *p* = 0.988; β_lnMean = +1.121 [+0.064, +2.179], *p* = 0.040).

In Figures 2B and 3B, arm-level lnCVR_paired fell significantly below zero in moderate/high-volume buckets (6–15 sets/wk: −0.059 [−0.102, −0.016], *p* = 0.009; ≥18 sets/wk: −0.090 [−0.139, −0.041], *p* = 0.002) and near-failure buckets (0 RIR: −0.114 [−0.207, −0.021], *p* = 0.020; 0.1–2 RIR: −0.078 [−0.145, −0.010], *p* = 0.029), while lnVR_paired remained flat near zero (−0.075 to +0.031 in Pelland; −0.194 to +0.024 in Robinson; all *p* > 0.18) alongside +6.3% to +9.3% mean gains.

### 3.2 Domain Hypotheses (H1–H4), Sensitivity Checks, and Sample-Size Gradient
None of H1–H4 were supported on either co-primary scale (Table 2; Figures 2–3). Excluding Robinson (2022)'s *n* = 3 arm from H2 direct pairs (*J* = 7, *k* = 18) gave ΔlnVR = +0.109 ([−0.091, +0.309], *p* = 0.220) and ΔlnCVR = +0.068 ([−0.090, +0.227], *p* = 0.319). Separating H3's unreported-timing trials (*J* = 4, *k* = 25, *df* = 2.8) from confirmed <72 h/48–120 h trials (*J* = 8, *k* = 31) did not alter conclusions (Table 2).

*Table 2. Domain hypothesis tests (H1–H4) symmetrically on ΔlnVR and ΔlnCVR using coherent-S CHE-REML, symmetric CR2 SEs, and Satterthwaite df.*

| Hypothesis | Test | ΔlnVR [95% CI] (*df*, *p*) | ΔlnCVR [95% CI] (*df*, *p*) | *J* (*k*) |
| :--- | :--- | :--- | :--- | :---: |
| H1 (Volume ≥18) | Crosses ≥18 vs. ≤15 sets/wk (diff) | −0.049 [−0.225, +0.127] (6.0, 0.522) | −0.057 [−0.228, +0.115] (6.0, 0.452) | 16 (63) |
| H2 (Fatigue 0–1) | Direct 0–1 vs. 2–5 RIR pairs | +0.017 [−0.274, +0.309] (6.6, 0.892) | +0.024 [−0.160, +0.208] (5.6, 0.755) | 8 (20) |
| H2 (Fatigue 0–2) | Direct 0–2 vs. >2–5 RIR pairs | +0.014 [−0.152, +0.180] (10.2, 0.853) | +0.002 [−0.133, +0.137] (9.2, 0.976) | 12 (33) |
| H2 (Strict failure) | 0 RIR vs. >0 RIR | −0.049 [−0.184, +0.086] (9.5, 0.437) | −0.067 [−0.194, +0.061] (9.7, 0.270) | 15 (40) |
| H2 (Stimulus zone) | ≤5 RIR vs. >5 RIR | +0.035 [−0.094, +0.163] (10.6, 0.565) | −0.001 [−0.136, +0.134] (12.0, 0.987) | 16 (37) |
| H3 (Swelling all) | Pelland ≥72 h vs. other (diff) | +0.123 [−0.096, +0.342] (11.2, 0.244) | +0.114 [−0.107, +0.336] (11.3, 0.281) | 19 (70) |
| H3 (Swelling known) | ≥72 h vs. confirmed <72 h/48–120 h | +0.144 [−0.097, +0.385] (11.8, 0.217) | +0.130 [−0.105, +0.366] (11.7, 0.250) | 15 (45) |
| H4 (Volume status) | Pelland trained − untrained | −0.158 [−0.330, +0.014] (16.2, 0.069) | −0.158 [−0.326, +0.011] (16.1, 0.064) | 19 (70) |
| H4 (RIR status) | Robinson trained − untrained | +0.092 [−0.109, +0.293] (19.6, 0.349) | +0.088 [−0.115, +0.290] (19.7, 0.377) | 26 (77) |

![Figure 2](../results/figures/fig2_volume_dose_response.png)
*Figure 2. Arm-level weekly set volume vs. mean hypertrophy (A) and pre-to-post lnCVR (B) across buckets ≤5, 6–15, 16–17, and ≥18 fractional sets/week (open square + asterisk denotes df < 4: 16–17 sets/week, df = 3.91).*

![Figure 3](../results/figures/fig3_rir_dose_response.png)
*Figure 3. Arm-level proximity to failure (RIR) vs. mean hypertrophy (A) and pre-to-post lnCVR (B) across buckets 0, 0.1–2, 2.1–5, 5.1–10, and >10 average RIR (open square + asterisk denotes df < 4: >10 RIR, df = 2.00).*

Weekly volume remained null across every sensitivity specification, including direct sets, unweighted total sets, strict volume-only trials, excluding Bickel (2011), whole-muscle imaging, modality-stratified *r*, winsorized row-level *r*, ρ, *r*_limb, LOSO, HKSJ, and Egger regression (Table 3; Figures 4–5).

Proximity to failure was likewise null across design, imaging, set/rep-equated, alternative-set-structure, *r*, and ρ checks, but displayed a sample-size gradient across uncoupled Egger regression (Table 3) and minimum arm-size thresholds: rising from *n* ≥ 6 (+0.029 / +0.010, *J* = 26, *k* = 76) and *n* ≥ 10 (+0.067 / +0.055, *J* = 18, *k* = 50, *p* = 0.205 / 0.281) to *n* ≥ 12 (ΔlnVR = +0.129 [+0.033, +0.225], *df* = 7.8, *p* = 0.015; ΔlnCVR = +0.103 [+0.008, +0.198], *p* = 0.037; *J* = 10, *k* = 36) and *n* ≥ 14 (+0.127, *df* = 3.8†, *p* = 0.068; ΔlnCVR = +0.101, *p* = 0.129; *J* = 6, *k* = 19).

Three diagnostics temper interpretation of this gradient. First, in *n* < 12 trials (*J* = 16, *k* = 41), unadjusted post ratios were positive (lnVR_post = +0.035 [−0.128, +0.198], *p* = 0.650; lnCVR_post = +0.019, *p* = 0.812), post-only Egger slopes were non-significant (lnVR_post: −1.500, *p* = 0.147; lnCVR_post: −1.332, *p* = 0.196), and ANCOVA attenuated *n* < 12 from ΔlnVR = −0.076 to −0.042 (*p* = 0.598; *n* ≥ 12: +0.160 [+0.032, +0.288], *p* = 0.020). Second, 4 of the 10 *n* ≥ 12 trials (18 of 36 contrasts) came from one velocity-loss group (Pablo de Olavide University [UPO]: ΔlnVR = +0.229 [+0.033, +0.425], *df* = 2.98†, *p* = 0.034; ΔlnCVR = +0.189 [−0.004, +0.382], *df* = 2.98†, *p* = 0.053), whereas the other 6 large trials were null (*df* = 3.8–3.9†; Table 3). Third, under uniform three-level laboratory clustering across all Robinson studies, overall estimates remained near zero (*J*_lab = 17), and *n* ≥ 12 dropped to *J*_lab = 4, *df* = 2.75 / 2.68† with non-significant intervals (Table 3).

*Table 3. Sensitivity and diagnostic analyses symmetrically across both ΔlnVR and ΔlnCVR. Daggers (†) denote Satterthwaite df < 4 (unreliable inference).*

| Sensitivity / Diagnostic Check | Weekly Volume (Pelland; *J* = 19) | Proximity to Failure (Robinson; *J* = 26) |
| :--- | :--- | :--- |
| Extreme-arm (ΔlnVR / ΔlnCVR) | +0.043 [−0.056, +0.142] / +0.009 [−0.087, +0.106] | +0.005 [−0.103, +0.113] / −0.015 [−0.118, +0.088] |
| Between-subject only | +0.001 [−0.124, +0.125] / −0.026 [−0.147, +0.095] (*J*=13) | +0.028 [−0.093, +0.149] / +0.006 [−0.115, +0.127] (*J*=21) |
| Arm *n* ≥ 8 / *n* ≥ 12 | *n*≥12: −0.006 [−0.088, +0.077] / −0.032 [−0.100, +0.036] (*J*=9) | *n*≥12: **+0.129 [+0.033, +0.225]** / **+0.103 [+0.008, +0.198]** (*J*=10) |
| *n* ≥ 12 excl. UPO lab (*df* < 4)† | N/A | +0.062 [−0.048, +0.172] / +0.044 [−0.080, +0.168] (*J*=6) |
| 3-level lab-clustered overall | N/A | −0.013 [−0.134, +0.108] / −0.029 [−0.149, +0.092] (*J*_lab=17, *df*=14.3) |
| 3-level lab-clustered *n* ≥ 12† | N/A | +0.125 [−0.083, +0.332] (*p*=0.146) / +0.100 [−0.096, +0.297] (*p*=0.191; *J*_lab=4) |
| Whole-muscle imaging only | +0.023 [−0.073, +0.120] / 0.000 [−0.093, +0.093] (*J*=18) | +0.024 [−0.078, +0.126] / +0.012 [−0.088, +0.111] (*J*=25) |
| 1D Thickness / 2D–3D Vol | 1D: −0.001 / −0.019; 2D–3D: +0.059 / +0.026 | 1D: +0.049 / +0.038; 2D–3D: −0.006 / −0.015 |
| Volume-only / Direct / All sets | Vol: +0.043/+0.008; Dir: +0.060/+0.029; All: +0.032/+0.004 | N/A |
| Excl. Bickel (2011) | +0.035 [−0.061, +0.131] / +0.012 [−0.080, +0.104] (*J*=18) | N/A |
| Set-eq. / Rep-eq. / Excl. alt. sets | N/A | Set: −0.041/−0.064; Rep: +0.090/+0.074; No alt: −0.012/−0.029 (*J*=19) |
| Modality-stratified / Row-level *r* | Mod: +0.039/+0.013; Row: +0.049/+0.023 | Mod: +0.021/+0.005; Row: +0.026/+0.008 |
| *r* = 0.50 → 0.95 (ΔlnVR; τ_total) | +0.058 (τ=0.036) → +0.031 (τ=0.195) | +0.038 (τ=0.000) → +0.014 (τ=0.277) |
| ρ ∈ [0.0, 0.9] (ΔlnVR / ΔlnCVR) | [+0.023, +0.036] / [−0.006, +0.008] | [+0.015, +0.024] / [−0.002, +0.008] |
| *r*_limb ∈ [0.00, 0.70] | [+0.032, +0.034] / [+0.004, +0.006] | [+0.019, +0.021] / [+0.005, +0.005] |
| LOSO range (ΔlnVR / ΔlnCVR) | [+0.003, +0.056] / [−0.027, +0.026] | [+0.005, +0.048] / [−0.011, +0.032] |
| Study-avg HKSJ (*df*, *p*) | +0.020 (*p*=0.634) / −0.007 (*p*=0.864; *df*=18) | +0.031 (*p*=0.530) / +0.017 (*p*=0.740; *df*=25) |
| Egger ΔlnVR (excl. *n*=3; excl. UPO) | +0.494 (*df*=5.5, *p*=0.310) | −1.886 (*p*=0.039); −1.385 (*p*=0.046); −1.578 (*p*=0.060) |
| Egger ΔlnCVR (excl. *n*=3; excl. UPO) | +0.261 (*df*=5.4, *p*=0.536) | −1.663 (*p*=0.028); −1.392 (*p*=0.054); −1.398 (*p*=0.047) |

![Figure 4](../results/figures/fig4_sensitivity_analysis.png)
*Figure 4. Sensitivity analysis of baseline-adjusted ΔlnVR (open squares) and ΔlnCVR (filled circles) across design, sample-size, imaging-dimensionality, exposure, modality-stratified r, and pre–post correlation choices.*

![Figure 5](../results/figures/fig5_study_forest.png)
*Figure 5. Per-study baseline-adjusted ΔlnCVR (±1.96·SE, conservative r = 1.0 within-study aggregation) sorted by minimum arm sample size for weekly volume (A; J = 19) and proximity to failure (B; J = 26), distinguishing Pareja-Blanco (2020, squat) and (2020, bench) among the four UPO trials in Panel B. Note: Table 3 and Figure 4 filter at the contrast level (both arms n ≥ 12), which in Panel A (Pelland weekly volume) additionally includes 2 of Aube (2022)'s 4 contrasts (J = 9).*

---

## 4. Discussion

Across 45 analysis clusters from 44 unique papers, higher weekly set volume increased mean hypertrophy with a consistent null across specifications for between-participant SD. Baseline anatomical variance remains the central sensitivity constraint: because baseline CVs average 16–19%, a 2–3% excess individual-response SD shifts ΔlnVR by only 0.006–0.017—well inside our ±0.09–0.10 CI half-widths. Thus, the volume data rule out only large excess response SDs (≥8.6% overall, comparable to typical 6–14-week mean hypertrophy of ~6–8%) and cannot distinguish modest differential trainability (dose-specific slopes) from general trainability or rank-order swaps (Robinson et al., 2025). Direct change-score SD ratios avoid baseline dilution but are attenuated by measurement error and sparse—especially in Robinson (*J* = 3 valid trials).

Heterogeneity estimation under imputed pre–post correlations warrants equal caution. Imputing a single high *r* (0.941 in Pelland; 0.902 in Robinson) sharply reduces sampling variance relative to *v*(lnVR_post); when true correlations are lower (as suggested by Pelland's ANCOVA *r*_eff = 0.788 and near-zero τ_total at *r* = 0.50–0.70), unmodeled sampling error transfers into REML τ². Moderate τ_total (0.18–0.24) and wide prediction intervals (±0.38 to ±0.50) at high imputed *r* therefore reflect sensitivity to *r* rather than established protocol-level heterogeneity. Similarly, within-arm negative lnCVR_paired in Figures 2B–3B reflects flat absolute SD changes alongside rising mean growth (additive scaling, and potentially negative baseline-to-change covariance), contrasting with Robinson's between-arm FE mean–variance slope (note that explicit-dummy FE models are heavily parameterized and may introduce collider bias via conditioning on post-training mean).

None of the four domain hypotheses (H1–H4) were supported. For H3, scan-timing metadata in Pelland are coarse and confounded with trial design (4 trials unreported; Robinson lacks scan timing altogether), preventing definitive separation of acute edema from true hypertrophy variance. For H4, volume estimates leaned slightly negative in trained relative to untrained lifters (*p* = 0.064–0.069), opposite the hypothesized direction and potentially reflecting cohort differences in training history, sex, age, or phase structure (e.g., Bickel 2011; sensitivity excluding Bickel remained null).

Proximity-to-failure evidence is inconclusive rather than a consistent null. The positive *n* ≥ 12 subset reflects three converging issues: (1) small-trial baseline regression-to-the-mean (*n* < 12 was positive on post-only ratios and attenuated under ANCOVA); (2) uniform three-level laboratory clustering, which lowers *n* ≥ 12 to *J*_lab = 4 and *df* = 2.7–2.8 (*p* = 0.146–0.191); and (3) protocol confounding in the four set-equated UPO velocity-loss trials, where closer-to-failure arms performed **1.7×–10.2×** more repetitions per set (with 3 of 4 VL0 arms performing 1 rep/set), bar-graph digitization in 3 of 4 trials, and shared VL0/VL20 reference SD shrinkage. Broader dataset noise—subjective RIR estimation error, heterogeneous failure definitions, alternative set structures (excluding them remained null, *J* = 19), and fractional set-counting ambiguity in volume trials—further limits precision.

### 4.1 Practical Applications
Current multi-arm trial data do not justify prescribing markedly higher weekly set volumes solely out of concern for widening between-participant response variability, nor do they identify an individual-variability penalty near failure. Practitioners seeking individualized prescriptions should rely on repeated athlete-level tracking (using validated, low-error measures) rather than assuming large dose-specific responder subtypes exist. Future multi-arm trials should routinely report change-score SDs, pre–post correlations, and typical measurement error—ideally using replicated within-participant designs—to resolve whether modest 2–3% dose-dependent response heterogeneity exists.

---

## 5. Declarations, Data, and Code Availability

**Data and Code Availability:** Raw data were sourced from the OSF repositories of Pelland et al. (2026; https://osf.io/6z3xu/) and Robinson et al. (2024; https://osf.io/7knsj/). The companion repository (https://github.com/efebekir/hypertrophy-dose-variability) provides `scripts/fetch_data.py`, `docs/protocol.md`, `scripts/run_analysis.py`, `scripts/additional_checks.py`, `scripts/crosscheck_r.R`, `scripts/make_figures.py`, `scripts/verify_stats.py`, and Supplementary Table S1 (`results/tables/table_s1_study_characteristics.csv`, preserving upstream OSF labels verbatim).

**Ethics Approval:** Not applicable (secondary analysis of publicly available, de-identified group summary statistics).

**Funding:** No funding was received for this work.

**Conflicts of Interest:** The author declares no competing interests.

**AI Assistance Disclosure:** Generative AI was used in an assistive capacity via Google Antigravity (Gemini models, December 2026), including separate sessions for code and manuscript auditing, literature metadata retrieval, Python/R scripting, figure and PDF generation, and prose editing. The author defined the research scope and hypotheses (H1–H4), verified all statistical analyses (including independent verification of 34 REML+CR2 and two FE-CR2 models in R *metafor* and *clubSandwich*), and takes full responsibility for the content and interpretation of the manuscript.

---

## References

- Atkinson, G., & Batterham, A. M. (2015). True and false interindividual differences in the physiological response to an intervention. *Experimental Physiology*, 100(6), 577–588. https://doi.org/10.1113/ep085070
- Nakagawa, S., Poulin, R., Mengersen, K., Reinhold, K., Engqvist, L., Lagisz, M., & Senior, A. M. (2015). Meta-analysis of variation: Ecological and evolutionary applications and beyond. *Methods in Ecology and Evolution*, 6(2), 143–152. https://doi.org/10.1111/2041-210x.12309
- Pelland, J. C., Remmert, J. F., Robinson, Z. P., Hinson, S. R., & Zourdos, M. C. (2026). The resistance training dose response: Meta-regressions exploring the effects of weekly volume and frequency on muscle hypertrophy and strength gains. *Sports Medicine*, 56(2), 481–505. (Published online December 2025). https://doi.org/10.1007/s40279-025-02344-w
- Pustejovsky, J. E., & Rodgers, M. A. (2019). Testing for funnel plot asymmetry of standardized mean differences. *Research Synthesis Methods*, 10(1), 57–71. https://doi.org/10.1002/jrsm.1332
- Pustejovsky, J. E., & Tipton, E. (2022). Meta-analysis with robust variance estimation: Expanding the range of working models. *Prevention Science*, 23(3), 425–438. https://doi.org/10.1007/s11121-021-01246-3
- Robinson, Z. P., Pelland, J. C., Remmert, J. F., Refalo, M. C., Jukić, I., Steele, J., & Zourdos, M. C. (2024). Exploring the dose–response relationship between estimated resistance training proximity to failure, strength gain, and muscle hypertrophy: A series of meta-regressions. *Sports Medicine*, 54(9), 2209–2231. https://doi.org/10.1007/s40279-024-02069-2
- Robinson, Z. P., Steele, J., Helms, E. R., Trexler, E. T., Hall, M. E., Huang, C.-J., et al. (2025). The effect of resistance training volume on individual-level skeletal muscle adaptations: A novel replicated within-participant unilateral trial. *bioRxiv*. https://doi.org/10.1101/2025.07.24.666533
- Senior, A. M., Viechtbauer, W., & Nakagawa, S. (2020). Revisiting and expanding the meta-analysis of variation: The log coefficient of variation ratio. *Research Synthesis Methods*, 11(4), 553–567. https://doi.org/10.1002/jrsm.1423
- Steele, J. (2026). Little evidence for meaningful additive intervention effect heterogeneity of resistance training upon strength and hypertrophy: Evidence from causal inference and meta-analytic variance comparisons in a large dataset of randomised controlled trials. *SportRxiv*. https://doi.org/10.51224/sportrxiv.783
- Steele, J., Fisher, J. P., Smith, D., Schoenfeld, B. J., Yang, Y., & Nakagawa, S. (2023). Meta-analysis of variation in sport and exercise science: Examples of application within resistance training research. *Journal of Sports Sciences*, 41(17), 1617–1634. https://doi.org/10.1080/02640414.2023.2286748
