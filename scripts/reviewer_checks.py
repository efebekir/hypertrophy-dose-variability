"""Revision 2: Post-hoc reviewer-proofing checks (uncoupled Egger, fixed IVW HKSJ, unilateral r_limb, rho grid)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats

from run_analysis import (
    TABLES_DIR,
    build_common_ref_contrasts,
    build_extreme_contrasts,
    fit_c,
    load_pelland,
    load_robinson,
)

ROOT = Path(__file__).resolve().parent.parent
OUT_JSON = ROOT / "results/reviewer_checks.json"


def study_averaged_hksj(df_c: pd.DataFrame, y_col: str, v_col: str) -> dict[str, Any]:
    """Aggregate to 1 IVW mean per study with exact conservative IVW variance (r_within=1), then univariate REML + HKSJ."""
    agg_rows = []
    for st, g in df_c.groupby("study_id", sort=False):
        v_i = g[v_col].to_numpy(dtype=float)
        y_i = g[y_col].to_numpy(dtype=float)
        w = 1.0 / v_i
        sw = float(np.sum(w))
        y_bar = float(np.sum(w * y_i) / sw)
        # Exact conservative variance of IVW mean assuming r_within = 1 across outcomes
        v_bar = float((np.sum(w * np.sqrt(v_i)) / sw) ** 2)
        agg_rows.append((st, y_bar, v_bar))
    agg = pd.DataFrame(agg_rows, columns=["study_id", "y", "v"])
    J = len(agg)
    if J < 2:
        return {"J": J, "est": float("nan"), "ci_low": float("nan"), "ci_high": float("nan"), "p_value": float("nan")}

    y = agg["y"].to_numpy()
    v = agg["v"].to_numpy()

    def neg_reml(log_t2: float) -> float:
        t2 = float(np.exp(log_t2))
        w = 1.0 / (v + t2)
        sw = np.sum(w)
        mu = np.sum(w * y) / sw
        return 0.5 * (np.sum(np.log(v + t2)) + np.log(sw) + np.sum(w * (y - mu) ** 2))

    res = optimize.minimize_scalar(neg_reml, bounds=(-23.0, 2.0), method="bounded")
    t2 = float(np.exp(res.x)) if res.success else 0.0
    if t2 < 1e-8:
        t2 = 0.0

    w = 1.0 / (v + t2)
    sw = float(np.sum(w))
    mu = float(np.sum(w * y) / sw)
    q_hksj = float(np.sum(w * (y - mu) ** 2) / max(J - 1, 1))
    se = float(np.sqrt(max(q_hksj, 1.0) / sw))
    df = J - 1
    t95 = float(stats.t.ppf(0.975, df=df))
    return {
        "J": int(J), "est": mu, "se": se, "df": int(df),
        "ci_low": mu - t95 * se, "ci_high": mu + t95 * se,
        "p_value": float(2.0 * (1.0 - stats.t.cdf(abs(mu / se), df=df))),
        "tau2": t2,
    }


def main() -> None:
    p_act, _, _ = load_pelland()
    r_act, _ = load_robinson()
    p_c, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design")
    r_c, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design")

    out: dict[str, Any] = {
        "baseline_balance": {},
        "egger_uncoupled": {},
        "rho_sensitivity": {"pelland": {}, "robinson": {}},
        "unilateral_r_limb_sensitivity": {"pelland": {}, "robinson": {}},
        "study_averaged_hksj": {},
    }

    # 1. Baseline balance (CR2 + Satterthwaite)
    for ds, df_c in [("pelland", p_c), ("robinson", r_c)]:
        out["baseline_balance"][f"{ds}_lnVR_pre"] = fit_c(df_c, "lnVR_pre", "v_lnVR_pre", "cov_ref_lnVR_post")
        out["baseline_balance"][f"{ds}_lnCVR_pre"] = fit_c(df_c, "lnCVR_pre", "v_lnCVR_pre", "cov_ref_lnCVR_post")

    # 2. Uncoupled Egger small-study test: d_lnCVR ~ sqrt(1/n_high + 1/n_low) (Pustejovsky & Rodgers, 2019)
    for ds, df_c in [("pelland", p_c), ("robinson", r_c)]:
        prec_n = np.sqrt(1.0 / df_c["n_high"].to_numpy(dtype=float) + 1.0 / df_c["n_low"].to_numpy(dtype=float))
        X_e = np.column_stack([np.ones(len(df_c)), prec_n])
        out["egger_uncoupled"][ds] = fit_c(df_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_e, param_index=1)

    # 3. Working correlation rho sensitivity
    for rho in [0.0, 0.2, 0.4, 0.6, 0.8, 0.9]:
        out["rho_sensitivity"]["pelland"][f"{rho:.1f}"] = fit_c(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", rho=rho)
        out["rho_sensitivity"]["robinson"][f"{rho:.1f}"] = fit_c(r_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", rho=rho)

    # 4. Unilateral cross-limb correlation r_limb sensitivity
    for rl in [0.0, 0.5, 0.7, 0.85, 0.90]:
        p_rl, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design", r_limb=rl)
        r_rl, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design", r_limb=rl)
        out["unilateral_r_limb_sensitivity"]["pelland"][f"{rl:.2f}"] = fit_c(p_rl, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
        out["unilateral_r_limb_sensitivity"]["robinson"][f"{rl:.2f}"] = fit_c(r_rl, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")

    # 5. Study-averaged univariate REML + HKSJ (fixed IVW variance)
    out["study_averaged_hksj"]["pelland_primary"] = study_averaged_hksj(p_c, "d_lnCVR", "v_d_lnCVR")
    out["study_averaged_hksj"]["robinson_primary"] = study_averaged_hksj(r_c, "d_lnCVR", "v_d_lnCVR")
    out["study_averaged_hksj"]["H1_volume_cross_18"] = study_averaged_hksj(
        p_c[(p_c["dose_high"] >= 18) & (p_c["dose_low"] < 18)], "d_lnCVR", "v_d_lnCVR"
    )
    out["study_averaged_hksj"]["H2_rir_fatigue_0_1_vs_2_5"] = study_averaged_hksj(
        r_c[(r_c["dose_high"] <= 1.0) & (r_c["dose_low"] >= 2.0) & (r_c["dose_low"] <= 5.0)], "d_lnCVR", "v_d_lnCVR"
    )
    out["study_averaged_hksj"]["H4_pelland_trained"] = study_averaged_hksj(p_c[p_c["train_status"] == "trained"], "d_lnCVR", "v_d_lnCVR")
    out["study_averaged_hksj"]["H4_pelland_untrained"] = study_averaged_hksj(p_c[p_c["train_status"] == "untrained"], "d_lnCVR", "v_d_lnCVR")

    # 6. Exploratory H4 study-level breakdown (all 20 Pelland studies, noting all 4 habitual-volume studies)
    hab_map = p_act.groupby("study_id")["habitual.sets.per.week.all"].first().to_dict()
    h4_rows = []
    for st, g in p_c.groupby("study_id", sort=False):
        w = 1.0 / g["v_d_lnCVR"].to_numpy(dtype=float)
        h4_rows.append({
            "study_id": st, "study_label": g["study_label"].iloc[0],
            "train_status": g["train_status"].iloc[0], "n_contrasts": len(g),
            "min_sets": float(g["dose_low"].min()), "max_sets": float(g["dose_high"].max()),
            "habitual_sets_per_week": hab_map.get(st, np.nan),
            "mean_d_lnRR": float(g["d_lnRR"].mean()),
            "ivw_d_lnCVR": float(np.sum(w * g["d_lnCVR"].to_numpy()) / np.sum(w)),
        })
    pd.DataFrame(h4_rows).sort_values(["train_status", "ivw_d_lnCVR"]).to_csv(TABLES_DIR / "h4_study_breakdown.csv", index=False)

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)

    print("=== REVIEWER CHECKS V2 COMPLETE ===")
    print("\n--- BASELINE BALANCE (CR2) ---")
    for k, r in out["baseline_balance"].items():
        print(f"  {k:20s}: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}] (df={r['df_satt']:.1f}, p={r['p_value']:.4f})")
    print("\n--- UNCOUPLED EGGER (sqrt(1/n1 + 1/n2), CR2) ---")
    for ds, r in out["egger_uncoupled"].items():
        print(f"  {ds:10s}: slope={r['est']:+.3f} [{r['ci_low']:+.3f}, {r['ci_high']:+.3f}] (df={r['df_satt']:.1f}, p={r['p_value']:.4f})")
    print("\n--- UNILATERAL r_limb SENSITIVITY (d_lnCVR) ---")
    for ds in ["pelland", "robinson"]:
        vals = [f"r_l={k}: {v['est']:+.4f} [{v['ci_low']:+.4f},{v['ci_high']:+.4f}]" for k, v in out["unilateral_r_limb_sensitivity"][ds].items()]
        print(f"  {ds:10s}: " + " | ".join(vals))
    print("\n--- STUDY-AVERAGED HKSJ (FIXED IVW VARIANCE) ---")
    for k, r in out["study_averaged_hksj"].items():
        print(f"  {k:28s}: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}] (df={r['df']}, p={r['p_value']:.4f})")


if __name__ == "__main__":
    main()
