# Results Summary: Does Resistance Training Dose Widen Inter-Individual Hypertrophy Variability?

**Executed:** 2026-12-20 against locked protocol [`docs/protocol.md`](protocol.md) (v1.1) via [`scripts/run_analysis.py`](../scripts/run_analysis.py).  
**Figures:** [`fig1_primary_contrasts.png`](../results/figures/fig1_primary_contrasts.png), [`fig2_volume_dose_response.png`](../results/figures/fig2_volume_dose_response.png), [`fig3_rir_dose_response.png`](../results/figures/fig3_rir_dose_response.png), [`fig4_sensitivity_multiverse.png`](../results/figures/fig4_sensitivity_multiverse.png).

---

## Headline Takeaways

1. **Sanity check passed (mean growth works as expected):** Within the exact same multi-arm contrasts, higher weekly volume increased mean hypertrophy by **+3.0%** (`ΔlnRR = +0.0300`, 95% CI `[+0.0121, +0.0480]`, $p = 0.0024$, $J = 20$) and training closer to failure increased mean hypertrophy by **+2.7%** (`ΔlnRR = +0.0264`, 95% CI `[+0.0106, +0.0421]`, $p = 0.0020$, $J = 26$).
2. **Primary finding — Practically equivalent to ZERO for both Volume and Proximity to Failure:**
   * **Weekly Volume (Pelland, $J = 20, k = 88$):** Baseline-adjusted **`ΔlnCVR = +0.0042`** (+0.4% relative variability, 95% CI `[-0.0311, +0.0395]`, $p = 0.806$) — **entirely inside our pre-specified $\pm 10\%$ equivalence zone (`[-0.0953, +0.0953]`)**. Even unscaled `ΔlnVR = +0.0332` (`[-0.0056, +0.0719]`, $p = 0.089$) stays inside $\pm 10\%$, and almost all of that tiny +3.3% SD increase is explained by the +3.0% mean increase.
   * **Proximity to Failure (Robinson, $J = 26, k = 100$):** Baseline-adjusted **`ΔlnCVR = -0.0051`** (-0.5% relative variability, 95% CI `[-0.0868, +0.0766]`, $p = 0.899$) — **also entirely inside the $\pm 10\%$ equivalence zone**. Note that raw post-training `lnVR_post = +0.0935` ($p = 0.084$) was driven by baseline arm imbalance and vanished once baseline-adjusted (`ΔlnVR = +0.0073`, $p = 0.873$).
3. **Independent confirmation via arm-based mean–variance regression:** Controlling for $\ln\bar{x}_{\text{post}}$, $\ln s_{\text{pre}}$, and study–measure fixed effects, dose slopes were null for both volume (`+0.0150` per +10 sets/wk, $p = 0.611$) and RIR (`-0.0066` per −3 RIR, $p = 0.706$).
4. **Rock-solid leave-one-study-out (LOSO) stability:** Dropping any single study keeps `ΔlnCVR` within `[-0.0039, +0.0133]` (Pelland) and `[-0.0179, +0.0174]` (Robinson).

---

## Scorecard for Your 4 Pre-Specified Hypotheses (H1–H4)

| Hypothesis | Pre-Specified Test (`ΔlnCVR`) | Estimate [95% CI] | $p$-value | $J$ ($k$) | Verdict |
| :--- | :--- | :--- | :---: | :---: | :--- |
| **H1:** Volume widens past $\ge 18$ sets/wk (after narrowing/flat at low–mod) | Contrasts crossing $\ge 18$ sets/wk (`high ≥ 18`, `low < 18`) | `-0.0352 [-0.0966, +0.0262]` | `0.211` | 7 (23) | **Not supported** (trend slightly negative; quadratic arm term `+0.0119`, $p = 0.356$) |
| **H1 (ref):** Low–moderate volume contrasts (`high ≤ 15`) | Within $\le 15$ sets/wk | `+0.0254 [-0.0210, +0.0719]` | `0.260` | 15 (48) | **Equivalent to zero** (inside $\pm 10\%$) |
| **H2:** Exponential fatigue at `0–1 RIR` widens variability vs. `2–5 RIR` | Fatigue zone (`0–1` vs. `2–5 RIR`) | `-0.0061 [-0.2168, +0.2046]` | `0.947` | 8 (20) | **No widening / imprecise** (wide CI due to $J=8$; strict `0` vs. `>0 RIR`: `-0.0606`, $p = 0.375$) |
| **H2 (ref):** Stimulus drop-off (`≤5` vs. `>5 RIR`) | Stimulus-threshold zone | `-0.0235 [-0.1477, +0.1006]` | `0.692` | 16 (47) | **Null** (near zero; CI slightly crosses $-0.095$) |
| **H3:** `<72h` swelling/edema inflates apparent volume variability | Pelland `≥72h` vs. `<72h / NR` | `≥72h: +0.0462 [-0.0339, +0.1262]`<br>`<72h/NR: -0.0136 [-0.0576, +0.0303]` | diff `0.133` | 8 vs 12 | **Not supported** (no inflation in `<72h / NR` trials; slightly higher point est in `≥72h`) |
| **H4:** Larger variability widening in **trained** vs. **untrained** | `trained − untrained` interaction | **Volume:** `-0.0692 [-0.1379, -0.0006]`<br>**RIR:** `+0.0206 [-0.1478, +0.1891]` | **0.048**<br>`0.803` | 20 (88)<br>26 (100) | **Refuted / opposite sign in Volume** (higher volume slightly narrowed CV in trained vs. untrained; null in RIR) |

---

## Primary Contrast Summary

| Metric | Weekly Volume (Pelland, $J=20, k=88$) | Proximity to Failure (Robinson, $J=26, k=100$) |
| :--- | :--- | :--- |
| **`lnVR_post`** (unadjusted post SD ratio) | `+0.0108 [-0.0807, +0.1023]`, $p = 0.807$ | `+0.0935 [-0.0136, +0.2006]`, $p = 0.084$ |
| **`lnCVR_post`** (unadjusted post CV ratio) | `-0.0091 [-0.0963, +0.0781]`, $p = 0.829$ | `+0.0583 [-0.0466, +0.1633]`, $p = 0.263$ |
| **`ΔlnVR`** (baseline-adjusted SD ratio) | `+0.0332 [-0.0056, +0.0719]`, $p = 0.089$ (*equiv. to 0*) | `+0.0073 [-0.0861, +0.1007]`, $p = 0.873$ |
| **`ΔlnCVR`** (baseline-adjusted CV ratio) | **`+0.0042 [-0.0311, +0.0395]`**, $p = 0.806$ (*equiv. to 0*) | **`-0.0051 [-0.0868, +0.0766]`**, $p = 0.899$ (*equiv. to 0*) |
| **`ΔlnRR`** (mean hypertrophy sanity check) | **`+0.0300 [+0.0121, +0.0480]`**, $p = 0.0024$ | **`+0.0264 [+0.0106, +0.0421]`**, $p = 0.0020$ |

*Empirical imputed pre–post correlations: Pelland $r = 0.903$, Robinson $r = 0.892$. Duplicate `(study, measure, group)` rows: 0 in both.*

---

## Reviewer-Proofing & Mathematical Verification Summary

Run via [`scripts/reviewer_checks.py`](../scripts/reviewer_checks.py) (kept separate from [`scripts/run_analysis.py`](../scripts/run_analysis.py) to preserve strict preregistration separation) and verified via [`scripts/verify_stats.py`](../scripts/verify_stats.py) (**4/4 automated math & integrity test suites passed**).

| Reviewer Check | Weekly Volume (Pelland) | Proximity to Failure (Robinson) |
| :--- | :--- | :--- |
| **Extreme-arm only (zero shared-arm overlap)** | `ΔlnCVR = +0.0036 [-0.0377, +0.0448]`, $p = 0.858$ ($J=20, k=52$, *equiv. to 0*) | `ΔlnCVR = -0.0018 [-0.0972, +0.0936]`, $p = 0.969$ ($J=26, k=59$) |
| **Baseline balance (`lnVR_pre` / `lnCVR_pre`)** | Balanced: `lnVR_pre = -0.0170` ($p=0.611$), `lnCVR_pre = -0.0095` ($p=0.726$) | Slight imbalance: `lnVR_pre = +0.0659` ($p=0.150$), explaining raw `lnVR_post = +0.0935` |
| **Working correlation $\rho \in [0.0, 0.9]$** | Rock-solid: `+0.0042` to `+0.0089` (all *equiv. to 0*) | Rock-solid: `-0.0181` to `-0.0038` |
| **Study-averaged REML + HKSJ (1 row/study)** | `+0.0055 [-0.0667, +0.0777]`, $p = 0.874$ (*equiv. to 0*) | `+0.0084 [-0.0857, +0.1025]`, $p = 0.855$ |
| **Egger small-study asymmetry (`ΔlnCVR ~ SE`)** | Null: `slope = -0.011`, $p = 0.981$ | Negative slope: `-2.125`, $p = 0.023$ (smaller RIR studies showed slightly narrower CV near failure) |

* **Exploratory H4 study-level breakdown** ([`results/tables/h4_study_breakdown.csv`](../results/tables/h4_study_breakdown.csv)): Among the 4 trained studies reporting habitual pre-study volume, **Bickel 2011** (habitual 27 sets/wk, assigned to 3 vs. 9 sets → `ΔlnCVR = -0.167`) and **Aube 2022** (habitual 13.5 sets/wk, assigned to 12 vs. 24 sets → `ΔlnCVR = -0.108`) are consistent with the **habitual-volume mismatch** explanation for why lower-volume arms showed wider relative spread in trained lifters.

---

## Honest Scientific Caveats
1. **Group-level summary data vs. individual-level cross-over:** `lnVR`/`lnCVR` tests *marginal* inter-individual variance across parallel/unilateral arms; it can rule out large net widening of population spread, though it cannot rule out rank-order swaps (where individual A thrives at high volume and B thrives at low volume with equal group SDs).
2. **Subgroup precision:** Overall primary estimates are tightly powered (both `ΔlnCVR` CIs fall cleanly inside $\pm 10\%$), whereas narrow regime subsets (`≥18 sets/wk`: $J=7$; `0–1 vs. 2–5 RIR`: $J=8$) have wider CIs and should be interpreted cautiously.
3. **Borderline H4 reversal in Volume ($p = 0.048$):** Because this went in the opposite direction of our directional hypothesis and sits right at $p = 0.048$ with $J = 9$ trained vs. $J = 11$ untrained studies, treat it as an **exploratory signal** rather than a confirmed effect.

---

## Next Step
If you're happy with these findings and figures, we can draft a **lean, SportRxiv-ready short report / manuscript** (`docs/manuscript_draft.md`) with full methods, tables, figure captions, and references—ready to polish or share!
