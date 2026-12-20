"""Reviewer-proofing robustness checks and exploratory H4 breakdown.

Kept separate from scripts/run_analysis.py to preserve strict preregistration separation.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats

from run_analysis import (
    EQUIV_BOUND,
    TABLES_DIR,
    build_contrasts,
    classify_equivalence,
    fit_clustered_meta,
    load_pelland,
    load_robinson,
)

ROOT = Path(__file__).resolve().parent.parent
OUT_JSON = ROOT / "results/reviewer_checks.json"


def build_extreme_contrasts(
    df: pd.DataFrame,
    dose_col: str,
    higher_is_more_dose: bool,
    design_col: str,
) -> pd.DataFrame:
    """Keep ONLY the single highest-dose vs. lowest-dose arm per (study_id, measure) cluster."""
    selected = []
    for (st, meas), g in df.groupby(["study_id", "measure"], sort=False):
        g_arms = g.drop_duplicates(subset=["group"]).copy()
        if g_arms[dose_col].nunique() < 2:
            continue
        # Deterministic sort: dose, then largest n, then smallest group id
        g_arms["_n_neg"] = -g_arms["n"].astype(float)
        if higher_is_more_dose:
            hi = g_arms.sort_values([dose_col, "_n_neg", "group"], ascending=[False, True, True]).iloc[0]
            lo = g_arms.sort_values([dose_col, "_n_neg", "group"], ascending=[True, True, True]).iloc[0]
        else:
            hi = g_arms.sort_values([dose_col, "_n_neg", "group"], ascending=[True, True, True]).iloc[0]
            lo = g_arms.sort_values([dose_col, "_n_neg", "group"], ascending=[False, True, True]).iloc[0]
        selected.append(hi.drop("_n_neg"))
        selected.append(lo.drop("_n_neg"))
    sub = pd.DataFrame(selected)
    contrasts, _ = build_contrasts(sub, dose_col, higher_is_more_dose, design_col)
    return contrasts


def add_baseline_columns(df_orig: pd.DataFrame, dose_col: str, higher_is_more_dose: bool, design_col: str) -> pd.DataFrame:
    """Compute lnVR_pre, v_lnVR_pre, lnCVR_pre, v_lnCVR_pre alongside all contrasts."""
    from itertools import combinations

    rows = []
    for (st, meas), g in df_orig.groupby(["study_id", "measure"], sort=False):
        g_arms = g.drop_duplicates(subset=["group"])
        if g_arms[dose_col].nunique() < 2:
            continue
        for a, b in combinations(g_arms.to_dict("records"), 2):
            da, db = float(a[dose_col]), float(b[dose_col])
            if da == db:
                continue
            hi, lo = ((a, b) if da > db else (b, a)) if higher_is_more_dose else ((a, b) if da < db else (b, a))
            n1, n2 = float(hi["n"]), float(lo["n"])
            m1, m2 = float(hi["pre.mean"]), float(lo["pre.mean"])
            s1, s2 = float(hi["pre.sd"]), float(lo["pre.sd"])
            cv1, cv2 = s1 / m1, s2 / m2
            bc = 1.0 / (2.0 * (n1 - 1.0)) - 1.0 / (2.0 * (n2 - 1.0))
            rows.append(
                {
                    "study_id": st,
                    "lnVR_pre": np.log(s1 / s2) + bc,
                    "v_lnVR_pre": 1.0 / (2.0 * (n1 - 1.0)) + 1.0 / (2.0 * (n2 - 1.0)),
                    "lnCVR_pre": np.log(cv1 / cv2) + bc,
                    "v_lnCVR_pre": cv1 ** 2 / n1 + 1.0 / (2.0 * (n1 - 1.0)) + cv2 ** 2 / n2 + 1.0 / (2.0 * (n2 - 1.0)),
                }
            )
    return pd.DataFrame(rows)


def study_averaged_hksj(df_c: pd.DataFrame, y_col: str, v_col: str) -> dict[str, Any]:
    """Aggregate to 1 IVW mean per study, then fit univariate REML + HKSJ t-CI across J independent studies."""
    agg_rows = []
    for st, g in df_c.groupby("study_id", sort=False):
        w = 1.0 / g[v_col].to_numpy(dtype=float)
        y = g[y_col].to_numpy(dtype=float)
        y_bar = float(np.sum(w * y) / np.sum(w))
        # Conservative study-level sampling variance: average variance (assumes r_within -> 1 across outcomes)
        v_bar = float(np.mean(g[v_col].to_numpy(dtype=float)))
        agg_rows.append((st, y_bar, v_bar))
    agg = pd.DataFrame(agg_rows, columns=["study_id", "y", "v"])
    J = len(agg)
    if J < 2:
        return {"J": J, "est": float("nan"), "ci_low": float("nan"), "ci_high": float("nan"), "p_value": float("nan"), "equiv": "insufficient_data"}

    y = agg["y"].to_numpy()
    v = agg["v"].to_numpy()

    def neg_reml(log_t2: float) -> float:
        t2 = float(np.exp(log_t2))
        w = 1.0 / (v + t2)
        sw = np.sum(w)
        mu = np.sum(w * y) / sw
        return 0.5 * (np.sum(np.log(v + t2)) + np.log(sw) + np.sum(w * (y - mu) ** 2))

    res = optimize.minimize_scalar(neg_reml, bounds=(-23.0, 1.6), method="bounded")
    t2 = float(np.exp(res.x)) if res.success else 0.0
    if t2 < 1e-9:
        t2 = 0.0

    w = 1.0 / (v + t2)
    sw = float(np.sum(w))
    mu = float(np.sum(w * y) / sw)
    q_hksj = float(np.sum(w * (y - mu) ** 2) / max(J - 1, 1))
    # Knapp-Hartung truncated (standard modification: q >= 1)
    se = float(np.sqrt(max(q_hksj, 1.0) / sw))
    df = J - 1
    t_crit = float(stats.t.ppf(0.975, df=df))
    ci_low, ci_high = mu - t_crit * se, mu + t_crit * se
    p_val = float(2.0 * (1.0 - stats.t.cdf(abs(mu / se), df=df)))
    return {
        "J": int(J),
        "est": mu,
        "se": se,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "p_value": p_val,
        "tau2": t2,
        "equiv": classify_equivalence(ci_low, ci_high, EQUIV_BOUND),
    }


def main() -> None:
    p_act, _, _ = load_pelland()
    r_act, _ = load_robinson()
    p_c, _ = build_contrasts(p_act, "sets.week.fractional", True, "design")
    r_c, _ = build_contrasts(r_act, "avg.rir", False, "within.between.design")

    p_ext = build_extreme_contrasts(p_act, "sets.week.fractional", True, "design")
    r_ext = build_extreme_contrasts(r_act, "avg.rir", False, "within.between.design")

    p_pre = add_baseline_columns(p_act, "sets.week.fractional", True, "design")
    r_pre = add_baseline_columns(r_act, "avg.rir", False, "within.between.design")

    out: dict[str, Any] = {
        "extreme_arm": {"pelland": {}, "robinson": {}},
        "baseline_balance": {},
        "egger_asymmetry": {},
        "rho_sensitivity": {"pelland": {}, "robinson": {}},
        "study_averaged_hksj": {},
    }

    # 1. Extreme-arm contrasts
    for metric, vcol in [
        ("lnVR_post", "v_lnVR_post"),
        ("lnCVR_post", "v_lnCVR_post"),
        ("d_lnVR", "v_d_lnVR"),
        ("d_lnCVR", "v_d_lnCVR"),
        ("d_lnRR", "v_d_lnRR"),
    ]:
        out["extreme_arm"]["pelland"][metric] = fit_clustered_meta(
            p_ext[metric].to_numpy(), p_ext[vcol].to_numpy(), p_ext["study_id"].to_numpy()
        )
        out["extreme_arm"]["robinson"][metric] = fit_clustered_meta(
            r_ext[metric].to_numpy(), r_ext[vcol].to_numpy(), r_ext["study_id"].to_numpy()
        )

    # 2. Baseline balance
    for ds, df_pre in [("pelland", p_pre), ("robinson", r_pre)]:
        out["baseline_balance"][f"{ds}_lnVR_pre"] = fit_clustered_meta(
            df_pre["lnVR_pre"].to_numpy(), df_pre["v_lnVR_pre"].to_numpy(), df_pre["study_id"].to_numpy()
        )
        out["baseline_balance"][f"{ds}_lnCVR_pre"] = fit_clustered_meta(
            df_pre["lnCVR_pre"].to_numpy(), df_pre["v_lnCVR_pre"].to_numpy(), df_pre["study_id"].to_numpy()
        )

    # 3. Egger-style small-study asymmetry (d_lnCVR ~ SE)
    for ds, df_c in [("pelland", p_c), ("robinson", r_c)]:
        se = np.sqrt(df_c["v_d_lnCVR"].to_numpy(dtype=float))
        X_e = np.column_stack([np.ones(len(df_c)), se])
        out["egger_asymmetry"][ds] = fit_clustered_meta(
            df_c["d_lnCVR"].to_numpy(), df_c["v_d_lnCVR"].to_numpy(), df_c["study_id"].to_numpy(), X=X_e, param_index=1
        )

    # 4. Working correlation rho sensitivity
    for rho in [0.0, 0.2, 0.4, 0.6, 0.8, 0.9]:
        out["rho_sensitivity"]["pelland"][f"{rho:.1f}"] = fit_clustered_meta(
            p_c["d_lnCVR"].to_numpy(), p_c["v_d_lnCVR"].to_numpy(), p_c["study_id"].to_numpy(), rho=rho
        )
        out["rho_sensitivity"]["robinson"][f"{rho:.1f}"] = fit_clustered_meta(
            r_c["d_lnCVR"].to_numpy(), r_c["v_d_lnCVR"].to_numpy(), r_c["study_id"].to_numpy(), rho=rho
        )

    # 5. Study-averaged HKSJ cross-check
    out["study_averaged_hksj"]["pelland_primary"] = study_averaged_hksj(p_c, "d_lnCVR", "v_d_lnCVR")
    out["study_averaged_hksj"]["robinson_primary"] = study_averaged_hksj(r_c, "d_lnCVR", "v_d_lnCVR")
    out["study_averaged_hksj"]["H1_volume_cross_18"] = study_averaged_hksj(
        p_c[(p_c["dose_high"] >= 18) & (p_c["dose_low"] < 18)], "d_lnCVR", "v_d_lnCVR"
    )
    out["study_averaged_hksj"]["H2_rir_fatigue_0_1_vs_2_5"] = study_averaged_hksj(
        r_c[(r_c["dose_high"] <= 1.0) & (r_c["dose_low"] >= 2.0) & (r_c["dose_low"] <= 5.0)], "d_lnCVR", "v_d_lnCVR"
    )
    out["study_averaged_hksj"]["H4_pelland_trained"] = study_averaged_hksj(
        p_c[p_c["train_status"] == "trained"], "d_lnCVR", "v_d_lnCVR"
    )
    out["study_averaged_hksj"]["H4_pelland_untrained"] = study_averaged_hksj(
        p_c[p_c["train_status"] == "untrained"], "d_lnCVR", "v_d_lnCVR"
    )

    # 6. Exploratory H4 study-level breakdown (Pelland)
    hab_map = p_act.groupby("study_id")["habitual.sets.per.week.all"].first().to_dict()
    h4_rows = []
    for st, g in p_c.groupby("study_id", sort=False):
        w = 1.0 / g["v_d_lnCVR"].to_numpy(dtype=float)
        h4_rows.append(
            {
                "study_id": st,
                "study_label": g["study_label"].iloc[0],
                "train_status": g["train_status"].iloc[0],
                "swelling_safe_72h": bool(g["swelling_safe_72h"].iloc[0]),
                "n_contrasts": len(g),
                "min_sets": float(g["dose_low"].min()),
                "max_sets": float(g["dose_high"].max()),
                "habitual_sets_per_week": hab_map.get(st, np.nan),
                "mean_d_lnRR": float(g["d_lnRR"].mean()),
                "ivw_d_lnCVR": float(np.sum(w * g["d_lnCVR"].to_numpy()) / np.sum(w)),
            }
        )
    h4_df = pd.DataFrame(h4_rows).sort_values(["train_status", "ivw_d_lnCVR"])
    h4_df.to_csv(TABLES_DIR / "h4_study_breakdown.csv", index=False)

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)

    print("=== REVIEWER-PROOFING CHECKS COMPLETE ===")
    print("\n--- 1. EXTREME-ARM CONTRASTS (Zero Shared-Arm Overlap) ---")
    for ds in ["pelland", "robinson"]:
        r = out["extreme_arm"][ds]["d_lnCVR"]
        rr = out["extreme_arm"][ds]["d_lnRR"]
        print(
            f"  {ds:10s} d_lnCVR: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}], "
            f"p={r['p_value']:.4f}, J={r['J']}, k={r['k']}, {r['equiv']} | d_lnRR={rr['est']:+.4f} (p={rr['p_value']:.4f})"
        )

    print("\n--- 2. BASELINE BALANCE (Pre-Training Arm Equivalence) ---")
    for k, r in out["baseline_balance"].items():
        print(f"  {k:20s}: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}], p={r['p_value']:.4f}")

    print("\n--- 3. EGGER SMALL-STUDY ASYMMETRY (Slope on SE) ---")
    for ds, r in out["egger_asymmetry"].items():
        print(f"  {ds:10s}: slope={r['est']:+.3f} [{r['ci_low']:+.3f}, {r['ci_high']:+.3f}], p={r['p_value']:.4f}")

    print("\n--- 4. WORKING CORRELATION RHO SENSITIVITY (d_lnCVR) ---")
    for ds in ["pelland", "robinson"]:
        vals = [f"rho={k}: {v['est']:+.4f} [{v['ci_low']:+.4f},{v['ci_high']:+.4f}]" for k, v in out["rho_sensitivity"][ds].items()]
        print(f"  {ds:10s}: " + " | ".join(vals))

    print("\n--- 5. STUDY-AVERAGED UNIVARIATE REML + HKSJ CROSS-CHECK ---")
    for k, r in out["study_averaged_hksj"].items():
        print(f"  {k:28s}: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}], p={r['p_value']:.4f}, J={r['J']}, {r['equiv']}")

    print("\n--- 6. EXPLORATORY H4 STUDY BREAKDOWN (PELLAND VOLUME) ---")
    print(h4_df[["study_label", "train_status", "min_sets", "max_sets", "habitual_sets_per_week", "mean_d_lnRR", "ivw_d_lnCVR"]].to_string(index=False))


if __name__ == "__main__":
    main()
