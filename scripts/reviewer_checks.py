"""Revision 3: Additional checks (fixed cov_ref_lnCVR_pre, Egger intercept + largest-n fit, rescaled r_limb)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats

from run_analysis import build_common_ref_contrasts, fit_c, load_pelland, load_robinson

ROOT = Path(__file__).resolve().parent.parent
OUT_JSON = ROOT / "results/reviewer_checks.json"


def study_averaged_hksj(df_c: pd.DataFrame, y_col: str, v_col: str) -> dict[str, Any]:
    agg_rows = []
    for st, g in df_c.groupby("study_id", sort=False):
        v_i = g[v_col].to_numpy(dtype=float)
        y_i = g[y_col].to_numpy(dtype=float)
        w = 1.0 / v_i
        sw = float(np.sum(w))
        y_bar = float(np.sum(w * y_i) / sw)
        v_bar = float((np.sum(w * np.sqrt(v_i)) / sw) ** 2)
        agg_rows.append((st, y_bar, v_bar))
    agg = pd.DataFrame(agg_rows, columns=["study_id", "y", "v"])
    J = len(agg)
    y, v = agg["y"].to_numpy(), agg["v"].to_numpy()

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
    q = float(np.sum(w * (y - mu) ** 2) / max(J - 1, 1))
    se = float(np.sqrt(max(q, 1.0) / sw))
    df = J - 1
    t95 = float(stats.t.ppf(0.975, df=df))
    return {"J": int(J), "est": mu, "se": se, "df": int(df), "ci_low": mu - t95 * se, "ci_high": mu + t95 * se, "p_value": float(2.0 * (1.0 - stats.t.cdf(abs(mu / se), df=df))), "tau2": t2}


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

    # 1. Baseline balance with CORRECT cov_ref_lnVR_pre / cov_ref_lnCVR_pre
    for ds, df_c in [("pelland", p_c), ("robinson", r_c)]:
        out["baseline_balance"][f"{ds}_lnVR_pre"] = fit_c(df_c, "lnVR_pre", "v_lnVR_pre", "cov_ref_lnVR_pre")
        out["baseline_balance"][f"{ds}_lnCVR_pre"] = fit_c(df_c, "lnCVR_pre", "v_lnCVR_pre", "cov_ref_lnCVR_pre")

    # 2. Uncoupled Egger (report intercept, slope, AND fitted value at largest observed n)
    for ds, df_c in [("pelland", p_c), ("robinson", r_c)]:
        prec_n = np.sqrt(1.0 / df_c["n_high"].to_numpy(dtype=float) + 1.0 / df_c["n_low"].to_numpy(dtype=float))
        X_e = np.column_stack([np.ones(len(df_c)), prec_n])
        icpt = fit_c(df_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_e, param_index=0)
        slp = fit_c(df_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_e, param_index=1)
        min_prec = float(np.min(prec_n))
        out["egger_uncoupled"][ds] = {
            "intercept": icpt,
            "slope": slp,
            "min_prec_largest_n": min_prec,
            "fitted_at_largest_n": float(icpt["est"] + slp["est"] * min_prec),
        }

    # 3. Working correlation rho sensitivity
    for rho in [0.0, 0.2, 0.4, 0.6, 0.8, 0.9]:
        out["rho_sensitivity"]["pelland"][f"{rho:.1f}"] = fit_c(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", rho=rho)
        out["rho_sensitivity"]["robinson"][f"{rho:.1f}"] = fit_c(r_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", rho=rho)

    # 4. Unilateral cross-limb change-score correlation r_limb sensitivity (properly rescaled cov_ref!)
    for rl in [0.0, 0.25, 0.50, 0.70]:
        p_rl, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design", r_limb=rl)
        r_rl, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design", r_limb=rl)
        out["unilateral_r_limb_sensitivity"]["pelland"][f"{rl:.2f}"] = fit_c(p_rl, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
        out["unilateral_r_limb_sensitivity"]["robinson"][f"{rl:.2f}"] = fit_c(r_rl, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")

    # 5. Study-averaged HKSJ (both d_lnVR and d_lnCVR)
    out["study_averaged_hksj"]["pelland_d_lnCVR"] = study_averaged_hksj(p_c, "d_lnCVR", "v_d_lnCVR")
    out["study_averaged_hksj"]["pelland_d_lnVR"] = study_averaged_hksj(p_c, "d_lnVR", "v_d_lnVR")
    out["study_averaged_hksj"]["robinson_d_lnCVR"] = study_averaged_hksj(r_c, "d_lnCVR", "v_d_lnCVR")
    out["study_averaged_hksj"]["robinson_d_lnVR"] = study_averaged_hksj(r_c, "d_lnVR", "v_d_lnVR")

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)

    print("=== REVIEWER CHECKS V3 COMPLETE ===")
    for ds in ["pelland", "robinson"]:
        e = out["egger_uncoupled"][ds]
        print(f"  Egger {ds:8s}: intercept={e['intercept']['est']:+.3f} (p={e['intercept']['p_value']:.4f}), slope={e['slope']['est']:+.3f} (df={e['slope']['df_satt']:.1f}, p={e['slope']['p_value']:.4f}), fit_largest_n={e['fitted_at_largest_n']:+.3f}")
    for ds in ["pelland", "robinson"]:
        vals = [f"r_l={k}: {v['est']:+.4f} [{v['ci_low']:+.4f},{v['ci_high']:+.4f}]" for k, v in out["unilateral_r_limb_sensitivity"][ds].items()]
        print(f"  r_limb {ds:8s}: " + " | ".join(vals))


if __name__ == "__main__":
    main()
