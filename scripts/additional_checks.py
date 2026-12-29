"""Additional sensitivity, Egger, ANCOVA, lab-clustering, and HKSJ checks."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats

from run_analysis import (
    UPO_LAB_STUDY_IDS,
    build_common_ref_contrasts,
    fit_3level_clustered_meta,
    fit_ancova,
    fit_c,
    load_pelland,
    load_robinson,
    min_sampling_eigenvalue,
)

ROOT = Path(__file__).resolve().parent.parent
OUT_JSON = ROOT / "results/additional_checks.json"


def study_averaged_hksj(df_c: pd.DataFrame, y_col: str, v_col: str) -> dict[str, Any]:
    """Conservative Borenstein r=1.0 within-study aggregation + truncated HKSJ REML."""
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
    return {
        "J": int(J), "est": mu, "se": se, "df": int(df),
        "ci_low": mu - t95 * se, "ci_high": mu + t95 * se,
        "p_value": float(2.0 * (1.0 - stats.t.cdf(abs(mu / se), df=df))),
        "tau2": t2, "q_hksj": q,
    }


def build_per_study_summary(df_c: pd.DataFrame, is_robinson: bool) -> list[dict[str, Any]]:
    rows = []
    for st, g in df_c.groupby("study_id", sort=False):
        st_str = str(st)
        entry: dict[str, Any] = {
            "study_id": st_str,
            "lab_id": str(g["lab_id"].iloc[0]),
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
            # Conservative Borenstein r=1.0 within-study SE
            se = float(np.sum(w * np.sqrt(v_i)) / sw)
            entry[m_col] = {
                "est": est, "se": se,
                "ci_low": est - 1.96 * se,
                "ci_high": est + 1.96 * se,
            }
        rows.append(entry)
    rows.sort(key=lambda r: (-r["n_min"], -r["n_max"], r["study_label"]))
    return rows


def run_egger(df_c: pd.DataFrame, metric: str) -> dict[str, Any]:
    prec_n = np.sqrt(1.0 / df_c["n_high"].to_numpy(dtype=float) + 1.0 / df_c["n_low"].to_numpy(dtype=float))
    X_e = np.column_stack([np.ones(len(df_c)), prec_n])
    return {
        "intercept": fit_c(df_c, metric, X=X_e, param_index=0),
        "slope": fit_c(df_c, metric, X=X_e, param_index=1),
    }


def main() -> None:
    p_act, _, p_r_emp, _, _ = load_pelland()
    r_act, r_r_emp, _, _ = load_robinson()
    p_c, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design")
    r_c, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design")

    out: dict[str, Any] = {
        "baseline_balance": {},
        "baseline_balance_between_only": {},
        "egger_uncoupled": {},
        "egger_uncoupled_d_lnVR": {},
        "egger_uncoupled_post": {},
        "egger_robinson_excl_n3": {},
        "egger_robinson_excl_upo": {},
        "ancova_subgroups": {},
        "ancova_r_grid": {"pelland": {}, "robinson": {}},
        "sample_size_sweep": {"pelland": [], "robinson": []},
        "large_trial_subsets": {},
        "robinson_n_ge_12_diagnostics": {},
        "robinson_lab_clustered_3level": {},
        "per_study_summary": {},
        "rho_sensitivity": {"pelland": {}, "robinson": {}},
        "rho_sensitivity_d_lnVR": {"pelland": {}, "robinson": {}},
        "unilateral_r_limb_sensitivity": {"pelland": {}, "robinson": {}},
        "unilateral_r_limb_sensitivity_d_lnVR": {"pelland": {}, "robinson": {}},
        "study_averaged_hksj": {},
    }

    for ds, df_c in [("pelland", p_c), ("robinson", r_c)]:
        out["baseline_balance"][f"{ds}_lnVR_pre"] = fit_c(df_c, "lnVR_pre")
        out["baseline_balance"][f"{ds}_lnCVR_pre"] = fit_c(df_c, "lnCVR_pre")
        df_b = df_c[df_c["design"] == "between"]
        out["baseline_balance_between_only"][f"{ds}_lnVR_pre"] = fit_c(df_b, "lnVR_pre")
        out["baseline_balance_between_only"][f"{ds}_lnCVR_pre"] = fit_c(df_b, "lnCVR_pre")

        out["egger_uncoupled"][ds] = run_egger(df_c, "d_lnCVR")
        out["egger_uncoupled_d_lnVR"][ds] = run_egger(df_c, "d_lnVR")
        out["egger_uncoupled_post"][f"{ds}_lnVR_post"] = run_egger(df_c, "lnVR_post")
        out["egger_uncoupled_post"][f"{ds}_lnCVR_post"] = run_egger(df_c, "lnCVR_post")

    r_no_n3 = r_c[(r_c["n_high"] > 3) & (r_c["n_low"] > 3)]
    out["egger_robinson_excl_n3"]["d_lnVR"] = run_egger(r_no_n3, "d_lnVR")
    out["egger_robinson_excl_n3"]["d_lnCVR"] = run_egger(r_no_n3, "d_lnCVR")
    r_no_upo = r_c[~r_c["study_id"].astype(str).isin(UPO_LAB_STUDY_IDS)]
    out["egger_robinson_excl_upo"]["d_lnVR"] = run_egger(r_no_upo, "d_lnVR")
    out["egger_robinson_excl_upo"]["d_lnCVR"] = run_egger(r_no_upo, "d_lnCVR")

    # Full sample-size threshold sweep (both arms n >= thresh)
    for ds, df_c in [("pelland", p_c), ("robinson", r_c)]:
        for thresh in [6, 8, 10, 11, 12, 13, 14]:
            sub = df_c[(df_c["n_high"] >= thresh) & (df_c["n_low"] >= thresh)]
            if sub["study_id"].nunique() < 3:
                continue
            d_vr = fit_c(sub, "d_lnVR")
            d_cvr = fit_c(sub, "d_lnCVR")
            d_rr = fit_c(sub, "d_lnRR")
            pre_vr = fit_c(sub, "lnVR_pre")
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

    # Robinson n >= 12 & n < 12 diagnostics + ANCOVA subgroups
    r12 = r_c[(r_c["n_high"] >= 12) & (r_c["n_low"] >= 12)]
    r_lt12 = r_c[(r_c["n_high"] < 12) | (r_c["n_low"] < 12)]

    out["ancova_subgroups"]["pelland_overall_lnVR"] = fit_ancova(p_c, "lnVR_post", "lnVR_pre", r_val=p_r_emp)
    out["ancova_subgroups"]["pelland_overall_lnCVR"] = fit_ancova(p_c, "lnCVR_post", "lnCVR_pre", r_val=p_r_emp)
    out["ancova_subgroups"]["robinson_overall_lnVR"] = fit_ancova(r_c, "lnVR_post", "lnVR_pre", r_val=r_r_emp)
    out["ancova_subgroups"]["robinson_n_ge_12_lnVR"] = fit_ancova(r12, "lnVR_post", "lnVR_pre", r_val=r_r_emp)
    out["ancova_subgroups"]["robinson_n_lt_12_lnVR"] = fit_ancova(r_lt12, "lnVR_post", "lnVR_pre", r_val=r_r_emp)
    out["ancova_subgroups"]["robinson_overall_lnCVR"] = fit_ancova(r_c, "lnCVR_post", "lnCVR_pre", r_val=r_r_emp)
    out["ancova_subgroups"]["robinson_n_ge_12_lnCVR"] = fit_ancova(r12, "lnCVR_post", "lnCVR_pre", r_val=r_r_emp)
    out["ancova_subgroups"]["robinson_n_lt_12_lnCVR"] = fit_ancova(r_lt12, "lnCVR_post", "lnCVR_pre", r_val=r_r_emp)

    for rv in [0.50, 0.70, 0.85, 0.95]:
        out["ancova_r_grid"]["pelland"][f"{rv:.2f}"] = {
            "lnVR": fit_ancova(p_c, "lnVR_post", "lnVR_pre", r_val=rv),
            "lnCVR": fit_ancova(p_c, "lnCVR_post", "lnCVR_pre", r_val=rv),
        }
        out["ancova_r_grid"]["robinson"][f"{rv:.2f}"] = {
            "lnVR": fit_ancova(r_c, "lnVR_post", "lnVR_pre", r_val=rv),
            "lnCVR": fit_ancova(r_c, "lnCVR_post", "lnCVR_pre", r_val=rv),
        }

    loso_vr, loso_cvr = [], []
    for st in r12["study_id"].unique():
        lbl = str(r12.loc[r12["study_id"] == st, "study_label"].iloc[0])
        s = r12[r12["study_id"] != st]
        rv = fit_c(s, "d_lnVR")
        rc = fit_c(s, "d_lnCVR")
        loso_vr.append({"dropped_study": lbl, "est": rv["est"], "df_satt": rv["df_satt"], "p_value": rv["p_value"]})
        loso_cvr.append({"dropped_study": lbl, "est": rc["est"], "df_satt": rc["df_satt"], "p_value": rc["p_value"]})

    r12_upo = r12[r12["study_id"].astype(str).isin(UPO_LAB_STUDY_IDS)]
    r12_ind = r12[~r12["study_id"].astype(str).isin(UPO_LAB_STUDY_IDS)]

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
            "d_lnVR": fit_c(r12_upo, "d_lnVR"),
            "d_lnCVR": fit_c(r12_upo, "d_lnCVR"),
        },
        "independent_labs_only": {
            "d_lnVR": fit_c(r12_ind, "d_lnVR"),
            "d_lnCVR": fit_c(r12_ind, "d_lnCVR"),
        },
        "small_trials_n_lt_12": {
            "lnVR_post": fit_c(r_lt12, "lnVR_post"),
            "lnCVR_post": fit_c(r_lt12, "lnCVR_post"),
            "d_lnVR": fit_c(r_lt12, "d_lnVR"),
            "d_lnCVR": fit_c(r_lt12, "d_lnCVR"),
        },
    }

    # Formal 3-level lab-clustered CHE-REML+CR2 (~ 1 | lab_id / study_id / obs_id), V blocked by study_id
    for label, sub in [("overall", r_c), ("n_ge_12", r12)]:
        for metric in ["d_lnVR", "d_lnCVR"]:
            out["robinson_lab_clustered_3level"][f"{label}_{metric}"] = fit_3level_clustered_meta(
                sub[metric].to_numpy(dtype=float),
                sub[f"v_{metric}"].to_numpy(dtype=float),
                sub["lab_id"].to_numpy(),
                sub["study_id"].to_numpy(),
                sub["arm_high_id"].to_numpy(),
                sub["arm_low_id"].to_numpy(),
                sub["measure"].to_numpy(),
                sub[f"v_hi_{metric}"].to_numpy(dtype=float),
                sub[f"v_lo_{metric}"].to_numpy(dtype=float),
                rho=0.6,
            )

    out["per_study_summary"]["pelland"] = build_per_study_summary(p_c, is_robinson=False)
    out["per_study_summary"]["robinson"] = build_per_study_summary(r_c, is_robinson=True)

    for rho in [0.0, 0.2, 0.4, 0.6, 0.8, 0.9]:
        for ds, df_c in [("pelland", p_c), ("robinson", r_c)]:
            res_cvr = fit_c(df_c, "d_lnCVR", rho=rho)
            res_vr = fit_c(df_c, "d_lnVR", rho=rho)
            res_cvr["min_S_eig"] = min_sampling_eigenvalue(
                df_c["v_d_lnCVR"].to_numpy(dtype=float), df_c["study_id"].to_numpy(), rho=rho,
                arm_high_id=df_c["arm_high_id"].to_numpy(), arm_low_id=df_c["arm_low_id"].to_numpy(),
                measure=df_c["measure"].to_numpy(),
                v_hi=df_c["v_hi_d_lnCVR"].to_numpy(dtype=float), v_lo=df_c["v_lo_d_lnCVR"].to_numpy(dtype=float),
            )
            res_vr["min_S_eig"] = min_sampling_eigenvalue(
                df_c["v_d_lnVR"].to_numpy(dtype=float), df_c["study_id"].to_numpy(), rho=rho,
                arm_high_id=df_c["arm_high_id"].to_numpy(), arm_low_id=df_c["arm_low_id"].to_numpy(),
                measure=df_c["measure"].to_numpy(),
                v_hi=df_c["v_hi_d_lnVR"].to_numpy(dtype=float), v_lo=df_c["v_lo_d_lnVR"].to_numpy(dtype=float),
            )
            out["rho_sensitivity"][ds][f"{rho:.1f}"] = res_cvr
            out["rho_sensitivity_d_lnVR"][ds][f"{rho:.1f}"] = res_vr

    for rl in [0.0, 0.25, 0.50, 0.70]:
        p_rl, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design", r_limb=rl)
        r_rl, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design", r_limb=rl)
        out["unilateral_r_limb_sensitivity"]["pelland"][f"{rl:.2f}"] = fit_c(p_rl, "d_lnCVR")
        out["unilateral_r_limb_sensitivity"]["robinson"][f"{rl:.2f}"] = fit_c(r_rl, "d_lnCVR")
        out["unilateral_r_limb_sensitivity_d_lnVR"]["pelland"][f"{rl:.2f}"] = fit_c(p_rl, "d_lnVR")
        out["unilateral_r_limb_sensitivity_d_lnVR"]["robinson"][f"{rl:.2f}"] = fit_c(r_rl, "d_lnVR")

    out["study_averaged_hksj"]["pelland_d_lnCVR"] = study_averaged_hksj(p_c, "d_lnCVR", "v_d_lnCVR")
    out["study_averaged_hksj"]["pelland_d_lnVR"] = study_averaged_hksj(p_c, "d_lnVR", "v_d_lnVR")
    out["study_averaged_hksj"]["robinson_d_lnCVR"] = study_averaged_hksj(r_c, "d_lnCVR", "v_d_lnCVR")
    out["study_averaged_hksj"]["robinson_d_lnVR"] = study_averaged_hksj(r_c, "d_lnVR", "v_d_lnVR")

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)

    print("=== ADDITIONAL CHECKS COMPLETE ===")
    for row in out["sample_size_sweep"]["robinson"]:
        vr, cvr = row["d_lnVR"], row["d_lnCVR"]
        print(f"  Robinson n>={row['min_n']:2d} (J={vr['J']:2d}, k={vr['k']:2d}, df={vr['df_satt']:.2f}): dVR={vr['est']:+.4f} (p={vr['p_value']:.4f}) | dCVR={cvr['est']:+.4f} (p={cvr['p_value']:.4f})")
    print("\n--- 3-LEVEL LAB-CLUSTERED ROBINSON ---")
    for k, v in out["robinson_lab_clustered_3level"].items():
        print(f"  {k:18s}: {v['est']:+.4f} [{v['ci_low']:+.4f}, {v['ci_high']:+.4f}] (se={v['se']:.4f}, df={v['df_satt']:.2f}, p={v['p_value']:.4f}, tau2_lab={v['tau2_lab']:.4f})")
    print("\n--- MIN EIGENVALUE OF COHERENT S ACROSS RHO ---")
    for rho_k in ["0.0", "0.6", "0.8", "0.9"]:
        pm = out["rho_sensitivity_d_lnVR"]["pelland"][rho_k]["min_S_eig"]
        rm = out["rho_sensitivity_d_lnVR"]["robinson"][rho_k]["min_S_eig"]
        print(f"  rho={rho_k}: Pelland min_eig={pm:.6e} | Robinson min_eig={rm:.6e}")


if __name__ == "__main__":
    main()
