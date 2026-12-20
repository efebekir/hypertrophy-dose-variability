# Pre-Specified Analysis Protocol: Does Resistance Training Dose Widen Inter-Individual Hypertrophy Variability?

**Status:** Locked pre-analysis v1.1 (2026-12-20) — no `lnVR`, `lnCVR`, or variance-ratio statistics were computed prior to locking this protocol.  
*Revision note:* Five methodological upgrades made prior to preprint submission (non-redundant common-reference contrasts with exact shared-reference covariance, CR2 + Satterthwaite *df*, uniform pooled *r* with exact *t*-quantile CI conversion, dose-varying fixed-effects mean–variance regression, and implied SD_IR / direct change-score lnVR_Δ analyses) are documented transparently in Section 2.4 of [`docs/manuscript_draft.md`](manuscript_draft.md).

---

## 1. Research Questions & Hypotheses

Claims of large "high vs. low volume responders" and "individualized proximity-to-failure tolerance" are widespread in hypertrophy programming. Prior meta-analyses of variation (Steele et al., 2023; SportRxiv 783, 2026) evaluated *trained vs. non-training control* variability, but **not** whether pushing training dose widens inter-individual response variability.

* **RQ1 (Weekly Set Volume):** Do higher weekly set volumes increase inter-individual variability in muscle hypertrophy relative to lower weekly set volumes?
* **RQ2 (Proximity to Failure / RIR):** Does training closer to momentary muscular failure (lower RIR) increase inter-individual variability in muscle hypertrophy relative to stopping further from failure?

### 1.1 Pre-Specified Domain Hypotheses (User-Defined)
* **H1 (Non-Linear Volume Variability Curve — Pelland):** Inter-individual variability narrows/compresses at low volume (~5 sets/wk), stays mostly flat across moderate volume (~8–15 sets/wk), and widens past a high-volume / MRV threshold (**$\ge 18$ sets/wk**).
  * *Pre-specified tests:* (a) Within-study contrasts crossing $\ge 18$ sets/wk (`sets_high >= 18` vs. `sets_low < 18`) compared against contrasts strictly within $\le 15$ sets/wk; (b) Arm-level regime buckets (`<=5`, `6-15`, `16-17`, `>=18` sets/wk) and natural-spline / quadratic fit on `lnCVR_paired`.
* **H2 (S-Curve Stimulus vs. Exponential Fatigue — Robinson):** Mean hypertrophy (`lnRR`) follows an S-shaped curve across RIR (flat from ~21 to ~15 RIR, rising steeply down to ~5 RIR, flattening at 0–5 RIR), while fatigue rises exponentially as sets approach 0 RIR—predicting potential variability widening in the high-fatigue zone (`0–1 RIR` vs. `2–5 RIR`) distinct from the stimulus-threshold drop-off (`<=5 RIR` vs. `>5 RIR`).
  * *Pre-specified tests:* (a) Fatigue-zone contrasts (`0–1 RIR` vs. `2–5 RIR`); (b) Strict failure (`0 RIR` vs. `>0 RIR`); (c) Stimulus-threshold contrasts (`<=5 RIR` vs. `>5 RIR`); (d) Paired non-linear curves of `lnRR` (mean) and `lnCVR_paired` (variability) across `avg.rir`.
* **H3 (Acute Swelling / Edema Confounder — Pelland):** Post-session scans taken $<72\text{h}$ after training may capture variable acute muscle edema rather than true myofibrillar hypertrophy.
  * *Pre-specified test:* Restrict to trials explicitly confirming `hypertrophy.measure.hours >= 72h` (`72`, `>=72`, `72-120`, `168`) and compare against `<72h / 48–72h / Not Reported`.
* **H4 (Training Status Moderation — Directional):** Dose-dependent variability widening (`lnCVR > 0`) is hypothesized to be **larger in `trained` than `untrained` lifters** (untrained lifters capture a larger share of their ceiling from suboptimal protocols).
  * *Pre-specified test:* Stratified `trained` vs. `untrained` pooled contrasts plus formal `dose × train.status` interaction in both datasets.

### 1.2 Data Licensing & Redistribution Note
* OpenAlex bibliographic metadata is **CC0 (public domain)**.
* Both OSF repositories (`osf.io/6z3xu` and `osf.io/7knsj`) have unspecified licenses; accordingly, we cite both primary papers prominently and any public repository release will fetch raw `.xlsx` files via a download script from the official OSF URLs rather than redistributing verbatim copies.

---

## 2. Novelty Audit Log (2026-12-19)

* **Sources checked:** OpenAlex citation graph for Steele et al. (2023, `10.1080/02640414.2023.2286748`, all 40 citing works through late 2026), OpenAlex full-text search (`lnCVR OR lnVR resistance training hypertrophy`), and Pelland et al.'s OSF script `Control.Group.Steele.2023.R` (confirmed to estimate only non-training control mean `ROMC`, not variance ratios).
* **Closest prior works:**
  * Steele et al. (*J. Sports Sci.*, 2023) & SportRxiv 783 (2026): evaluated *RT vs. non-training control* variance heterogeneity, not dose-dependent volume or RIR effects.
  * BioRxiv `10.1101/2025.07.24.666533` (2025): single replicated within-participant unilateral volume trial, not a meta-analysis.
  * Pelland et al. (*Sports Med.*, 2025) & Robinson et al. (*Sports Med.*, 2024): modeled mean hypertrophy (`ROMC` and `SMCR`), not variance ratios.
* **Conclusion:** No existing meta-analysis or preprint has tested dose-dependent `lnVR`/`lnCVR` across weekly volume or proximity to failure.

---

## 3. Data Sources & Eligibility

1. **Volume dataset — Pelland et al. (2025), [`osf.io/6z3xu`](https://osf.io/6z3xu/):**
   * File: `data/raw/pelland_volume/Extracted_Data.xlsx` (`outcome == "Hypertrophy"`).
   * Eligibility: Complete raw `n`, `pre.mean`, `post.mean`, `pre.sd` (or `pre.se * sqrt(n)`), `post.sd` (or `post.se * sqrt(n)`), and active training (`sets.week.fractional > 0`; excludes 11 non-training control rows `CONT`/`CT` from 2 studies).
   * **Eligible sample:** 200 active rows across 34 studies; **20 multi-arm volume studies, 52 study–measure clusters, 88 high-vs-low pairwise contrasts** (`|Δ sets/wk|` median 6.0, range 1.4–36.0; median arm $n = 11$, range 7–35). Between-subject subset: 15 studies, 40 clusters, 74 contrasts.
2. **Proximity-to-failure dataset — Robinson et al. (2024), [`osf.io/7knsj`](https://osf.io/7knsj/):**
   * File: `data/raw/robinson_ptf/V2.PTF.Data.xlsx` (`outcome == "Hypertrophy"`).
   * Eligibility: Complete raw `n`, `pre.mean`, `post.mean`, `pre.sd`, `post.sd`.
   * **Eligible sample:** 140/140 rows across 26 studies; **26 multi-arm RIR studies, 59 study–measure clusters, 100 closer-vs-further pairwise contrasts** (`|Δ avg.rir|` median 3.81, range 0.50–21.0; median arm $n = 11$, range 3–32). Between-subject subset: 21 studies, 52 clusters, 87 contrasts. Equated breakdown: `set` (64), `rep` (54), `both` (22).
3. **Dataset overlap:** One potential overlapping study (`Lasevicius 2019`); Volume and RIR are analyzed separately, so there is no double-counting.

---

## 4. Primary Analyses (Within-Study High-Dose vs. Low-Dose Contrasts)

For every study–measure cluster with $\ge 2$ active arms differing in dose, pair higher-dose vs. lower-dose arms (`higher sets/wk` vs. `lower sets/wk` in Pelland; `lower avg.rir` vs. `higher avg.rir` in Robinson). Positive values indicate **greater variability in the higher-dose / closer-to-failure arm**.

### 4.1 Small-Sample Bias-Corrected Effect Sizes (Nakagawa et al., 2015; Senior et al., 2020)
* **Post-training Log Variability Ratio:**
  $$\ln\text{VR}_{\text{post}} = \ln\!\left(\frac{s_{\text{high}}}{s_{\text{low}}}\right) + \frac{1}{2(n_{\text{high}}-1)} - \frac{1}{2(n_{\text{low}}-1)}$$
  with independent-arm sampling variance $v_{\ln\text{VR}} = \frac{1}{2(n_{\text{high}}-1)} + \frac{1}{2(n_{\text{low}}-1)}$.
* **Post-training Log Coefficient of Variation Ratio (controls for mean–variance scaling):**
  $$\ln\text{CVR}_{\text{post}} = \ln\!\left(\frac{\text{CV}_{\text{high}}}{\text{CV}_{\text{low}}}\right) + \frac{1}{2(n_{\text{high}}-1)} - \frac{1}{2(n_{\text{low}}-1)}$$
  with sampling variance $v_{\ln\text{CVR}} = \frac{s_{\text{high}}^2}{n_{\text{high}}\bar{x}_{\text{high}}^2} + \frac{1}{2(n_{\text{high}}-1)} + \frac{s_{\text{low}}^2}{n_{\text{low}}\bar{x}_{\text{low}}^2} + \frac{1}{2(n_{\text{low}}-1)}$ (assuming independent mean and SD under normality).
* **Baseline-Adjusted Difference-in-Variability (primary guard against baseline randomization imbalance):**
  $$\Delta\ln\text{VR} = \ln\text{VR}_{\text{post}} - \ln\text{VR}_{\text{pre}}, \qquad \Delta\ln\text{CVR} = \ln\text{CVR}_{\text{post}} - \ln\text{CVR}_{\text{pre}}$$
  with pre–post correlated sampling variance $v_{\Delta} = v_{\text{post}} + v_{\text{pre}} - 2\rho_{\text{var}}\sqrt{v_{\text{post}}v_{\text{pre}}}$, where $\rho_{\text{var}} = r^2$ (for $\ln\text{VR}$, using empirical imputed pre–post $r$ as primary and $r \in \{0.5, 0.7, 0.85, 0.95\}$ in sensitivity).

### 4.2 Hierarchical Modeling & Dose Scaling
* Fit random-effects / multilevel meta-analytic models clustered by `study` (with cluster-robust variance estimation, CRVE, to account for multiple measures and shared arms within multi-arm studies):
  1. **Intercept-only model** (overall high-dose vs. low-dose $\ln\text{VR}_{\text{post}}$, $\ln\text{CVR}_{\text{post}}$, $\Delta\ln\text{VR}$, $\Delta\ln\text{CVR}$).
  2. **Dose-difference meta-regression** (regressing contrast $\ln\text{CVR}$ and $\Delta\ln\text{CVR}$ on $|\Delta\text{sets/wk}|$ per +10 sets or $|\Delta\text{RIR}|$ per -3 RIR).
* **Arm-Based Mean–Variance Regression (Nakagawa et al., 2015; Steele et al., 2023):**
  Model $\ln s_{\text{post}} \sim \ln\bar{x}_{\text{post}} + \ln s_{\text{pre}} + \text{dose} + \text{weeks} + \text{train.status}$ (clustered by study–measure) so the empirical mean–variance scaling slope $\beta$ is estimated freely rather than fixed to 1.

---

## 5. Secondary Analyses (Full-Sample Continuous Dose-Response)

Across all eligible active arms (Pelland: 200 rows / 34 studies; Robinson: 140 rows / 26 studies):
* Compute paired pre-to-post $\ln\text{VR}_{\text{paired}} = \ln(s_{\text{post}}/s_{\text{pre}})$ and $\ln\text{CVR}_{\text{paired}} = \ln(\text{CV}_{\text{post}}/\text{CV}_{\text{pre}})$ with paired sampling variances.
* Fit study-clustered meta-regressions on continuous `sets.week.fractional` (Pelland) and `avg.rir` (Robinson), adjusted for `weeks` and `train.status`.

---

## 6. Pre-Specified Sensitivity Checks (Mini-Multiverse)

1. **Between-subject parallel trials only** (excluding within-subject unilateral/mixed designs).
2. **Whole-muscle imaging only** (excluding muscle fiber biopsy CSA).
3. **Pre–post correlation $r$ grid:** $r \in \{0.50, 0.70, 0.85, 0.95\}$ plus empirical imputed $r$.
4. **Exposure / design variants:** Pelland `sets.week.direct` & `sets.week.all`; Robinson `set`-equated vs. `rep`-equated subsets.
5. **Subgroups & influence:** `trained` vs. `untrained`; leave-one-study-out (LOSO) influence check.

---

## 7. Interpretation & Practical Equivalence Threshold

To separate statistical noise from practically meaningful responder divergence, we pre-specify a **$\pm 10\%$ relative variability shift** ($|\ln\text{CVR}| = \ln(1.10) \approx 0.0953$, i.e., $\text{CVR} \in [0.91, 1.10]$) as the smallest practically meaningful difference:
* **Meaningful divergence:** 95% CI entirely $> +0.0953$ (or $< -0.0953$).
* **Practically equivalent to zero (no meaningful dose effect on variability):** 95% CI entirely within $[-0.0953, +0.0953]$.
* **Inconclusive / imprecise:** 95% CI crosses $\pm 0.0953$ while including 0.
