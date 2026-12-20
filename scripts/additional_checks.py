"""Additional sensitivity, baseline-balance, Egger, sample-size sweep, lab-clustering, and HKSJ checks."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats

from run_analysis import build_common_ref_contrasts, fit_c, load_pelland, load_robinson

ROOT = Path(__file__).resolve().parent.parent
OUT_JSON = ROOT / "results/additional_checks.json"
UPO_LAB_STUDY_IDS = {"1", "3", "5", "24"}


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


def build_per_study_summary(df_c: pd.DataFrame, is_robinson: bool) -> list[dict[str, Any]]:
    rows = []
    for st, g in df_c.groupby("study_id", sort=False):
        st_str = str(st)
        entry: dict[str, Any] = {
            "study_id": st_str,
            "study_label": str(g["study_label"].iloc[0]),
            "k": int(len(g)),
            "n_min": int(min(g["n_high"].min(), g["n_low"].min())),
            "n_max": int(max(g["n_high"].max(), g["n_low"].max())),
            "design": str(g["design"].iloc[0]),
            "is_upo_lab": bool(is_robinson and st_str in UPO_LAB_STUDY_IDS),
        }
        for m_col, v_col in [("d_lnVR", "v_d_lnVR"), ("d_lnCVR", "v_d_lnCVR")]:
            v_i = g[v_col].to_numpy(dtype=float)
            y_i = g[m_col].to_numpy(dtype=float)
            w = 1.0 / v_i
            sw = float(np.sum(w))
            est = float(np.sum(w * y_i) / sw)
            se = float(np.sum(w * np.sqrt(v_i)) / sw)
            entry[m_col] = {
                "est": est,
                "se": se,
                "ci_low": est - 1.96 * se,
                "ci_high": est + 1.96 * se,
            }
        rows.append(entry)
    rows.sort(key=lambda r: (-r["n_min"], -r["n_max"], r["study_label"]))
    return rows


def main() -> None:
    p_act, _, _ = load_pelland()
    r_act, _ = load_robinson()
    p_c, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design")
    r_c, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design")

    out: dict[str, Any] = {
        "baseline_balance": {},
        "egger_uncoupled": {},
        "sample_size_sweep": {"pelland": [], "robinson": []},
        "large_trial_subsets": {},
        "robinson_n_ge_12_diagnostics": {},
        "per_study_summary": {},
        "rho_sensitivity": {"pelland": {}, "robinson": {}},
        "unilateral_r_limb_sensitivity": {"pelland": {}, "robinson": {}},
        "study_averaged_hksj": {},
    }

    for ds, df_c in [("pelland", p_c), ("robinson", r_c)]:
        out["baseline_balance"][f"{ds}_lnVR_pre"] = fit_c(df_c, "lnVR_pre", "v_lnVR_pre", "cov_ref_lnVR_pre")
        out["baseline_balance"][f"{ds}_lnCVR_pre"] = fit_c(df_c, "lnCVR_pre", "v_lnCVR_pre", "cov_ref_lnCVR_pre")

    for ds, df_c in [("pelland", p_c), ("robinson", r_c)]:
        prec_n = np.sqrt(1.0 / df_c["n_high"].to_numpy(dtype=float) + 1.0 / df_c["n_low"].to_numpy(dtype=float))
        X_e = np.column_stack([np.ones(len(df_c)), prec_n])
        icpt = fit_c(df_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_e, param_index=0)
        slp = fit_c(df_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_e, param_index=1)
        out["egger_uncoupled"][ds] = {"intercept": icpt, "slope": slp}

    # Full sample-size threshold sweep (both arms n >= thresh)
    for ds, df_c in [("pelland", p_c), ("robinson", r_c)]:
        for thresh in [6, 8, 10, 11, 12, 13, 14]:
            sub = df_c[(df_c["n_high"] >= thresh) & (df_c["n_low"] >= thresh)]
            if sub["study_id"].nunique() < 3:
                continue
            d_vr = fit_c(sub, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR")
            d_cvr = fit_c(sub, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
            d_rr = fit_c(sub, "d_lnRR", "v_d_lnRR", "cov_ref_d_lnRR")
            pre_vr = fit_c(sub, "lnVR_pre", "v_lnVR_pre", "cov_ref_lnVR_pre")
            out["sample_size_sweep"][ds].append({
                "min_n": thresh,
                "d_lnVR": d_vr,
                "d_lnCVR": d_cvr,
                "d_lnRR": d_rr,
                "lnVR_pre": pre_vr,
            })
            if thresh in (12, 14):
                out["large_trial_subsets"][f"{ds}_n_ge_{thresh}_d_lnVR"] = d_vr
                out["large_trial_subsets"][f"{ds}_n_ge_{thresh}_d_lnCVR"] = d_cvr

    # Robinson n >= 12 diagnostics: LOSO + UPO velocity-loss lab clustering + small trials (n < 12)
    r12 = r_c[(r_c["n_high"] >= 12) & (r_c["n_low"] >= 12)]
    loso_vr, loso_cvr = [], []
    for st in r12["study_id"].unique():
        lbl = str(r12.loc[r12["study_id"] == st, "study_label"].iloc[0])
        s = r12[r12["study_id"] != st]
        rv = fit_c(s, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR")
        rc = fit_c(s, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
        loso_vr.append({"dropped_study": lbl, "est": rv["est"], "df_satt": rv["df_satt"], "p_value": rv["p_value"]})
        loso_cvr.append({"dropped_study": lbl, "est": rc["est"], "df_satt": rc["df_satt"], "p_value": rc["p_value"]})

    r12_upo = r12[r12["study_id"].astype(str).isin(UPO_LAB_STUDY_IDS)]
    r12_ind = r12[~r12["study_id"].astype(str).isin(UPO_LAB_STUDY_IDS)]
    r_lt12 = r_c[(r_c["n_high"] < 12) | (r_c["n_low"] < 12)]

    out["robinson_n_ge_12_diagnostics"] = {
        "loso_d_lnVR": {
            "min_est": min(x["est"] for x in loso_vr),
            "max_est": max(x["est"] for x in loso_vr),
            "min_p": min(x["p_value"] for x in loso_vr),
            "max_p": max(x["p_value"] for x in loso_vr),
            "runs": loso_vr,
        },
        "loso_d_lnCVR": {
            "min_est": min(x["est"] for x in loso_cvr),
            "max_est": max(x["est"] for x in loso_cvr),
            "min_p": min(x["p_value"] for x in loso_cvr),
            "max_p": max(x["p_value"] for x in loso_cvr),
            "runs": loso_cvr,
        },
        "upo_velocity_loss_lab_only": {
            "d_lnVR": fit_c(r12_upo, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR"),
            "d_lnCVR": fit_c(r12_upo, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR"),
        },
        "independent_labs_only": {
            "d_lnVR": fit_c(r12_ind, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR"),
            "d_lnCVR": fit_c(r12_ind, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR"),
        },
        "small_trials_n_lt_12": {
            "d_lnVR": fit_c(r_lt12, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR"),
            "d_lnCVR": fit_c(r_lt12, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR"),
        },
    }

    out["per_study_summary"]["pelland"] = build_per_study_summary(p_c, is_robinson=False)
    out["per_study_summary"]["robinson"] = build_per_study_summary(r_c, is_robinson=True)

    for rho in [0.0, 0.2, 0.4, 0.6, 0.8, 0.9]:
        out["rho_sensitivity"]["pelland"][f"{rho:.1f}"] = fit_c(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", rho=rho)
        out["rho_sensitivity"]["robinson"][f"{rho:.1f}"] = fit_c(r_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", rho=rho)

    for rl in [0.0, 0.25, 0.50, 0.70]:
        p_rl, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design", r_limb=rl)
        r_rl, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design", r_limb=rl)
        out["unilateral_r_limb_sensitivity"]["pelland"][f"{rl:.2f}"] = fit_c(p_rl, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
        out["unilateral_r_limb_sensitivity"]["robinson"][f"{rl:.2f}"] = fit_c(r_rl, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")

    out["study_averaged_hksj"]["pelland_d_lnCVR"] = study_averaged_hksj(p_c, "d_lnCVR", "v_d_lnCVR")
    out["study_averaged_hksj"]["pelland_d_lnVR"] = study_averaged_hksj(p_c, "d_lnVR", "v_d_lnVR")
    out["study_averaged_hksj"]["robinson_d_lnCVR"] = study_averaged_hksj(r_c, "d_lnCVR", "v_d_lnCVR")
    out["study_averaged_hksj"]["robinson_d_lnVR"] = study_averaged_hksj(r_c, "d_lnVR", "v_d_lnVR")

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)

    print("=== ADDITIONAL CHECKS COMPLETE ===")
    for row in out["sample_size_sweep"]["robinson"]:
        vr, cvr = row["d_lnVR"], row["d_lnCVR"]
        print(f"  Robinson n>={row['min_n']:2d} (J={vr['J']:2d}, df={vr['df_satt']:.1f}): dVR={vr['est']:+.3f} (p={vr['p_value']:.3f}) | dCVR={cvr['est']:+.3f} (p={cvr['p_value']:.3f})")
    diag = out["robinson_n_ge_12_diagnostics"]
    ind_vr = diag["independent_labs_only"]["d_lnVR"]
    ind_cvr = diag["independent_labs_only"]["d_lnCVR"]
    print(f"  Robinson n>=12 independent labs (J={ind_vr['J']}): dVR={ind_vr['est']:+.3f} (p={ind_vr['p_value']:.3f}) | dCVR={ind_cvr['est']:+.3f} (p={ind_cvr['p_value']:.3f})")


if __name__ == "__main__":
    main()
