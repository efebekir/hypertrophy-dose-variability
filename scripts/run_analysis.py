"""Preregistered dose-dependent meta-analysis of variation (lnVR / lnCVR) on muscle hypertrophy.

Implements docs/protocol.md (v1.1) on:
  - Pelland et al. (2025) Weekly Volume & Frequency (osf.io/6z3xu)
  - Robinson et al. (2024) Proximity to Failure / RIR (osf.io/7knsj)
"""

from __future__ import annotations

import json
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parent.parent
PELLAND_XLSX = ROOT / "data/raw/pelland_volume/Extracted_Data.xlsx"
ROBINSON_XLSX = ROOT / "data/raw/robinson_ptf/V2.PTF.Data.xlsx"
TABLES_DIR = ROOT / "results/tables"
FIGURES_DIR = ROOT / "results/figures"
SUMMARY_JSON = ROOT / "results/summary.json"

EQUIV_BOUND = float(np.log(1.10))  # +/-10% CVR (~0.09531)
SWEL_72H_VALUES = {"72", "≥72", ">=72", "72-120", "168"}


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    mask = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    v = values[mask]
    w = weights[mask]
    if len(v) == 0:
        return np.nan
    order = np.argsort(v)
    v, w = v[order], w[order]
    cum = np.cumsum(w) / np.sum(w)
    return float(v[np.searchsorted(cum, 0.5)])


def classify_equivalence(ci_low: float, ci_high: float, bound: float = EQUIV_BOUND) -> str:
    if not (np.isfinite(ci_low) and np.isfinite(ci_high)):
        return "invalid"
    if ci_low > bound:
        return "meaningful_increase"
    if ci_high < -bound:
        return "meaningful_decrease"
    if ci_low >= -bound and ci_high <= bound:
        return "equivalent_to_zero"
    return "inconclusive"


def fit_clustered_meta(
    y: np.ndarray,
    v: np.ndarray,
    clusters: np.ndarray,
    X: np.ndarray | None = None,
    rho: float = 0.6,
    param_index: int = 0,
) -> dict[str, Any]:
    """Correlated Hierarchical Effects (CHE) REML meta-analysis with study-level CR1 sandwich SEs."""
    y = np.asarray(y, dtype=float)
    v = np.asarray(v, dtype=float)
    clusters = np.asarray(clusters)
    if X is None:
        X = np.ones((len(y), 1), dtype=float)
    else:
        X = np.asarray(X, dtype=float)
        if X.ndim == 1:
            X = X[:, None]

    valid = np.isfinite(y) & np.isfinite(v) & (v > 0) & np.all(np.isfinite(X), axis=1)
    y, v, clusters, X = y[valid], v[valid], clusters[valid], X[valid]
    k = len(y)
    p = X.shape[1]
    uniq_clusters = np.unique(clusters)
    J = len(uniq_clusters)

    if k < p + 1 or J < 2:
        return {
            "k": int(k),
            "J": int(J),
            "est": float("nan"),
            "se": float("nan"),
            "ci_low": float("nan"),
            "ci_high": float("nan"),
            "p_value": float("nan"),
            "tau2_study": float("nan"),
            "tau2_within": float("nan"),
            "equiv": "insufficient_data",
        }

    # Group indices by study cluster
    blocks = [np.where(clusters == c)[0] for c in uniq_clusters]

    def build_V_blocks(tau2_s: float, tau2_w: float) -> list[np.ndarray]:
        V_list = []
        for idx in blocks:
            vi = v[idx]
            sd = np.sqrt(vi)
            S = rho * np.outer(sd, sd)
            np.fill_diagonal(S, vi)
            m = len(idx)
            V_b = S + tau2_s * np.ones((m, m)) + tau2_w * np.eye(m)
            V_list.append(V_b)
        return V_list

    def neg_reml(params: np.ndarray) -> float:
        tau2_s, tau2_w = np.exp(params[0]), np.exp(params[1])
        V_list = build_V_blocks(tau2_s, tau2_w)
        XtWX = np.zeros((p, p))
        XtWy = np.zeros(p)
        logdet_V = 0.0
        V_invs = []
        for idx, V_b in zip(blocks, V_list):
            sign, ld = np.linalg.slogdet(V_b)
            if sign <= 0:
                return 1e12
            logdet_V += ld
            V_inv = np.linalg.inv(V_b)
            V_invs.append(V_inv)
            Xi = X[idx]
            yi = y[idx]
            XtWX += Xi.T @ V_inv @ Xi
            XtWy += Xi.T @ V_inv @ yi
        sign_x, ld_x = np.linalg.slogdet(XtWX)
        if sign_x <= 0:
            return 1e12
        beta = np.linalg.solve(XtWX, XtWy)
        quad = 0.0
        for idx, V_inv in zip(blocks, V_invs):
            r = y[idx] - X[idx] @ beta
            quad += float(r.T @ V_inv @ r)
        return 0.5 * (logdet_V + ld_x + quad)

    # Optimize on log scale with safe bounds (tau2 in [1e-10, 5.0])
    res = optimize.minimize(
        neg_reml,
        x0=np.array([-6.0, -6.0]),
        method="L-BFGS-B",
        bounds=[(-23.0, 1.6), (-23.0, 1.6)],
    )
    tau2_s = float(np.exp(res.x[0])) if res.success else 0.0
    tau2_w = float(np.exp(res.x[1])) if res.success else 0.0
    if tau2_s < 1e-9:
        tau2_s = 0.0
    if tau2_w < 1e-9:
        tau2_w = 0.0

    V_list = build_V_blocks(tau2_s, tau2_w)
    XtWX = np.zeros((p, p))
    XtWy = np.zeros(p)
    V_invs = []
    for idx, V_b in zip(blocks, V_list):
        V_inv = np.linalg.inv(V_b)
        V_invs.append(V_inv)
        Xi = X[idx]
        XtWX += Xi.T @ V_inv @ Xi
        XtWy += Xi.T @ V_inv @ y[idx]

    bread = np.linalg.inv(XtWX)
    beta = bread @ XtWy

    # Cluster-robust sandwich (CR1 with small-sample J/(J-1) scaling)
    meat = np.zeros((p, p))
    for idx, V_inv in zip(blocks, V_invs):
        Xi = X[idx]
        ei = y[idx] - Xi @ beta
        u = Xi.T @ V_inv @ ei
        meat += np.outer(u, u)

    scale = J / max(J - 1, 1)
    cov_cr = scale * (bread @ meat @ bread)
    est = float(beta[param_index])
    se = float(np.sqrt(max(cov_cr[param_index, param_index], 1e-16)))
    df = max(J - p, 1)
    t_crit = float(stats.t.ppf(0.975, df=df))
    ci_low = est - t_crit * se
    ci_high = est + t_crit * se
    p_val = float(2.0 * (1.0 - stats.t.cdf(abs(est / se), df=df)))

    return {
        "k": int(k),
        "J": int(J),
        "df": int(df),
        "est": est,
        "se": se,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "p_value": p_val,
        "tau2_study": tau2_s,
        "tau2_within": tau2_w,
        "equiv": classify_equivalence(ci_low, ci_high),
    }


def load_pelland() -> tuple[pd.DataFrame, pd.DataFrame, float]:
    df = pd.read_excel(PELLAND_XLSX, sheet_name="Data")
    hyp = df[df["outcome"] == "Hypertrophy"].copy()

    # Recover SD from SE where missing
    hyp["pre.sd"] = hyp["pre.sd"].where(hyp["pre.sd"].notna(), hyp["pre.se"] * np.sqrt(hyp["n"]))
    hyp["post.sd"] = hyp["post.sd"].where(hyp["post.sd"].notna(), hyp["post.se"] * np.sqrt(hyp["n"]))

    # Recover empirical pre-post r (matching 1.Setup.R)
    delta_t = hyp["delta.t.value"].copy()
    if "delta.p.value" in hyp.columns:
        p_t = stats.t.ppf(1.0 - pd.to_numeric(hyp["delta.p.value"], errors="coerce") / 2.0, df=hyp["n"] - 1)
        delta_t = delta_t.where(delta_t.notna(), p_t)
    delta_se = hyp["delta.se"].copy()
    num = hyp["delta.mean"].where(hyp["delta.mean"].notna(), hyp["post.mean"] - hyp["pre.mean"])
    delta_se = delta_se.where(delta_se.notna(), np.abs(num / delta_t))
    if "delta.ci.upper" in hyp.columns and "delta.ci.lower" in hyp.columns:
        delta_se = delta_se.where(delta_se.notna(), (hyp["delta.ci.upper"] - hyp["delta.ci.lower"]) / 3.92)
    delta_sd = hyp["delta.sd"].where(hyp["delta.sd"].notna(), delta_se * np.sqrt(hyp["n"]))
    ri = (hyp["pre.sd"] ** 2 + hyp["post.sd"] ** 2 - delta_sd ** 2) / (2.0 * hyp["pre.sd"] * hyp["post.sd"])
    ri = ri.where((ri > -1.0) & (ri < 1.0))
    r_emp = weighted_median(ri.to_numpy(dtype=float), hyp["n"].to_numpy(dtype=float))
    hyp["ri_emp"] = ri.fillna(r_emp)

    # Complete raw filter
    complete = (
        (hyp["n"] > 2)
        & (hyp["pre.mean"] > 0)
        & (hyp["post.mean"] > 0)
        & (hyp["pre.sd"] > 0)
        & (hyp["post.sd"] > 0)
    )
    hyp = hyp[complete].copy()
    hyp["swelling_safe_72h"] = hyp["hypertrophy.measure.hours"].astype(str).str.strip().isin(SWEL_72H_VALUES)
    hyp["whole_muscle"] = hyp["hyp.whole.or.fiber"].astype(str).str.strip().str.lower() == "whole"
    hyp["study_id"] = hyp["number"].astype(str)
    hyp["study_label"] = hyp["first.author"].astype(str).str.strip() + " " + hyp["year"].astype(str)

    controls = hyp[hyp["sets.week.fractional"] == 0].copy()
    active = hyp[hyp["sets.week.fractional"] > 0].copy()
    return active, controls, r_emp


def load_robinson() -> tuple[pd.DataFrame, float]:
    df = pd.read_excel(ROBINSON_XLSX, sheet_name="Dataset")
    hyp = df[df["outcome"] == "Hypertrophy"].copy()

    hyp["pre.sd"] = hyp["pre.sd"].where(hyp["pre.sd"].notna(), hyp["pre.se"] * np.sqrt(hyp["n"]))
    hyp["post.sd"] = hyp["post.sd"].where(hyp["post.sd"].notna(), hyp["post.se"] * np.sqrt(hyp["n"]))

    delta_sd = hyp["delta.sd"].copy()
    ri = (hyp["pre.sd"] ** 2 + hyp["post.sd"] ** 2 - delta_sd ** 2) / (2.0 * hyp["pre.sd"] * hyp["post.sd"])
    ri = ri.where((ri > -1.0) & (ri < 1.0))
    r_emp = weighted_median(ri.to_numpy(dtype=float), hyp["n"].to_numpy(dtype=float))
    hyp["ri_emp"] = ri.fillna(r_emp)

    complete = (
        (hyp["n"] > 2)
        & (hyp["pre.mean"] > 0)
        & (hyp["post.mean"] > 0)
        & (hyp["pre.sd"] > 0)
        & (hyp["post.sd"] > 0)
    )
    hyp = hyp[complete].copy()
    m_low = hyp["measure"].astype(str).str.lower()
    hyp["whole_muscle"] = ~(m_low.str.contains("biopsy") | m_low.str.contains("biospy") | m_low.str.contains("fiber"))
    hyp["study_id"] = hyp["study"].astype(str)
    hyp["study_label"] = hyp["author.year"].astype(str).str.strip()
    return hyp, r_emp


def compute_arm_effects(df: pd.DataFrame, r_override: float | None = None) -> pd.DataFrame:
    out = df.copy()
    r = r_override if r_override is not None else out["ri_emp"].to_numpy(dtype=float)
    cv_pre = out["pre.sd"] / out["pre.mean"]
    cv_post = out["post.sd"] / out["post.mean"]
    n = out["n"].to_numpy(dtype=float)

    out["cv_pre"] = cv_pre
    out["cv_post"] = cv_post
    out["lnRR_paired"] = np.log(out["post.mean"] / out["pre.mean"])
    out["v_lnRR_paired"] = (cv_pre ** 2 + cv_post ** 2 - 2.0 * r * cv_pre * cv_post) / n
    out["lnVR_paired"] = np.log(out["post.sd"] / out["pre.sd"])
    out["v_lnVR_paired"] = (1.0 - r ** 2) / (n - 1.0)
    out["lnCVR_paired"] = np.log(cv_post / cv_pre)
    out["v_lnCVR_paired"] = out["v_lnRR_paired"] + out["v_lnVR_paired"]
    return out


def build_contrasts(
    df: pd.DataFrame,
    dose_col: str,
    higher_is_more_dose: bool,
    design_col: str,
    r_override: float | None = None,
) -> tuple[pd.DataFrame, int]:
    """Form all within-study, within-measure high-dose vs. low-dose pairwise arm contrasts."""
    dup_count = int(df.duplicated(subset=["study_id", "measure", "group"]).sum())
    rows = []
    for (st, meas), g in df.groupby(["study_id", "measure"], sort=False):
        g_arms = g.drop_duplicates(subset=["group"])
        if g_arms[dose_col].nunique() < 2:
            continue
        recs = g_arms.to_dict("records")
        for a, b in combinations(recs, 2):
            da, db = float(a[dose_col]), float(b[dose_col])
            if da == db:
                continue
            if higher_is_more_dose:
                hi, lo = (a, b) if da > db else (b, a)
            else:
                hi, lo = (a, b) if da < db else (b, a)

            n1, n2 = float(hi["n"]), float(lo["n"])
            m1_pre, m2_pre = float(hi["pre.mean"]), float(lo["pre.mean"])
            m1_post, m2_post = float(hi["post.mean"]), float(lo["post.mean"])
            s1_pre, s2_pre = float(hi["pre.sd"]), float(lo["pre.sd"])
            s1_post, s2_post = float(hi["post.sd"]), float(lo["post.sd"])
            cv1_pre, cv2_pre = s1_pre / m1_pre, s2_pre / m2_pre
            cv1_post, cv2_post = s1_post / m1_post, s2_post / m2_post
            r1 = r_override if r_override is not None else float(hi["ri_emp"])
            r2 = r_override if r_override is not None else float(lo["ri_emp"])

            bias_corr = 1.0 / (2.0 * (n1 - 1.0)) - 1.0 / (2.0 * (n2 - 1.0))
            lnVR_post = np.log(s1_post / s2_post) + bias_corr
            v_lnVR_post = 1.0 / (2.0 * (n1 - 1.0)) + 1.0 / (2.0 * (n2 - 1.0))
            lnCVR_post = np.log(cv1_post / cv2_post) + bias_corr
            v_lnCVR_post = cv1_post ** 2 / n1 + 1.0 / (2.0 * (n1 - 1.0)) + cv2_post ** 2 / n2 + 1.0 / (2.0 * (n2 - 1.0))

            lnVR_pre = np.log(s1_pre / s2_pre) + bias_corr
            lnCVR_pre = np.log(cv1_pre / cv2_pre) + bias_corr

            d_lnVR = lnVR_post - lnVR_pre
            v_d_lnVR = (1.0 - r1 ** 2) / (n1 - 1.0) + (1.0 - r2 ** 2) / (n2 - 1.0)

            d_lnCVR = lnCVR_post - lnCVR_pre
            v_d_lnCVR = (
                (cv1_pre ** 2 + cv1_post ** 2 - 2.0 * r1 * cv1_pre * cv1_post) / n1
                + (1.0 - r1 ** 2) / (n1 - 1.0)
                + (cv2_pre ** 2 + cv2_post ** 2 - 2.0 * r2 * cv2_pre * cv2_post) / n2
                + (1.0 - r2 ** 2) / (n2 - 1.0)
            )

            d_lnRR = np.log(m1_post / m1_pre) - np.log(m2_post / m2_pre)
            v_d_lnRR = (
                (cv1_pre ** 2 + cv1_post ** 2 - 2.0 * r1 * cv1_pre * cv1_post) / n1
                + (cv2_pre ** 2 + cv2_post ** 2 - 2.0 * r2 * cv2_pre * cv2_post) / n2
            )

            rows.append(
                {
                    "study_id": st,
                    "study_label": hi["study_label"],
                    "measure": meas,
                    "design": str(hi[design_col]).strip().lower(),
                    "train_status": str(hi["train.status"]).strip().lower(),
                    "whole_muscle": bool(hi["whole_muscle"]),
                    "swelling_safe_72h": bool(hi.get("swelling_safe_72h", False)),
                    "set_rep_equated": str(hi.get("set.rep.equated", "")).strip().lower(),
                    "weeks": float(hi["weeks"]),
                    "dose_high": float(hi[dose_col]),
                    "dose_low": float(lo[dose_col]),
                    "abs_delta_dose": abs(float(hi[dose_col]) - float(lo[dose_col])),
                    "n_high": n1,
                    "n_low": n2,
                    "lnVR_post": lnVR_post,
                    "v_lnVR_post": v_lnVR_post,
                    "lnCVR_post": lnCVR_post,
                    "v_lnCVR_post": v_lnCVR_post,
                    "d_lnVR": d_lnVR,
                    "v_d_lnVR": v_d_lnVR,
                    "d_lnCVR": d_lnCVR,
                    "v_d_lnCVR": v_d_lnCVR,
                    "d_lnRR": d_lnRR,
                    "v_d_lnRR": v_d_lnRR,
                }
            )
    return pd.DataFrame(rows), dup_count


def arm_mean_variance_regression(df: pd.DataFrame, dose_col: str, dose_scale: float) -> dict[str, Any]:
    """Within study-measure fixed-effects WLS of ln(s_post) on ln(mean_post), ln(s_pre), ln(mean_pre), dose."""
    d = df.copy()
    d["cluster_sm"] = d["study_id"].astype(str) + "||" + d["measure"].astype(str)
    counts = d.groupby("cluster_sm")["group"].transform("nunique")
    d = d[counts >= 2].copy()

    d["y"] = np.log(d["post.sd"])
    d["x_mpost"] = np.log(d["post.mean"])
    d["x_spre"] = np.log(d["pre.sd"])
    d["x_mpre"] = np.log(d["pre.mean"])
    d["x_dose"] = d[dose_col].astype(float) / dose_scale
    d["w"] = 2.0 * (d["n"].astype(float) - 1.0)

    cols = ["y", "x_mpost", "x_spre", "x_mpre", "x_dose"]
    # Weighted within-cluster demeaning (exact FE absorption)
    for col in cols:
        wmean = d.groupby("cluster_sm").apply(lambda g: np.average(g[col], weights=g["w"]), include_groups=False)
        d[col + "_dm"] = d[col] - d["cluster_sm"].map(wmean)

    X = d[["x_mpost_dm", "x_spre_dm", "x_mpre_dm", "x_dose_dm"]].to_numpy(dtype=float)
    y = d["y_dm"].to_numpy(dtype=float)
    w = d["w"].to_numpy(dtype=float)
    W_sqrt = np.sqrt(w)
    Xw = X * W_sqrt[:, None]
    yw = y * W_sqrt

    XtWX_inv = np.linalg.inv(Xw.T @ Xw)
    beta = XtWX_inv @ (Xw.T @ yw)
    resid = y - X @ beta

    clusters = d["study_id"].to_numpy()
    uniq = np.unique(clusters)
    J = len(uniq)
    p = X.shape[1]
    meat = np.zeros((p, p))
    for c in uniq:
        idx = clusters == c
        u = (X[idx] * w[idx, None]).T @ resid[idx]
        meat += np.outer(u, u)
    cov = (J / max(J - 1, 1)) * (XtWX_inv @ meat @ XtWX_inv)
    se = np.sqrt(np.diag(cov))
    df_t = max(J - p, 1)
    t_crit = float(stats.t.ppf(0.975, df=df_t))

    def pack(idx: int) -> dict[str, float]:
        est = float(beta[idx])
        s = float(se[idx])
        return {
            "est": est,
            "se": s,
            "ci_low": est - t_crit * s,
            "ci_high": est + t_crit * s,
            "p_value": float(2.0 * (1.0 - stats.t.cdf(abs(est / s), df=df_t))),
        }

    return {
        "k_arms": int(len(d)),
        "J_studies": int(J),
        "beta_ln_mean_post": pack(0),
        "beta_ln_sd_pre": pack(1),
        "beta_dose_per_unit": pack(3),
        "dose_scale": dose_scale,
    }


def run_loso(df_c: pd.DataFrame, y_col: str, v_col: str) -> dict[str, Any]:
    studies = df_c["study_id"].unique()
    ests = []
    for st in studies:
        sub = df_c[df_c["study_id"] != st]
        res = fit_clustered_meta(sub[y_col].to_numpy(), sub[v_col].to_numpy(), sub["study_id"].to_numpy())
        ests.append((st, str(df_c.loc[df_c["study_id"] == st, "study_label"].iloc[0]), res["est"]))
    df_l = pd.DataFrame(ests, columns=["study_id", "study_label", "est_without"])
    min_row = df_l.loc[df_l["est_without"].idxmin()]
    max_row = df_l.loc[df_l["est_without"].idxmax()]
    return {
        "min_est": float(min_row["est_without"]),
        "min_dropped": str(min_row["study_label"]),
        "max_est": float(max_row["est_without"]),
        "max_dropped": str(max_row["study_label"]),
    }


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    p_act, p_ctrl, p_r_emp = load_pelland()
    r_act, r_r_emp = load_robinson()

    p_arm = compute_arm_effects(p_act)
    r_arm = compute_arm_effects(r_act)
    p_c, p_dups = build_contrasts(p_act, "sets.week.fractional", True, "design")
    r_c, r_dups = build_contrasts(r_act, "avg.rir", False, "within.between.design")

    p_c.to_csv(TABLES_DIR / "pelland_contrasts.csv", index=False)
    r_c.to_csv(TABLES_DIR / "robinson_contrasts.csv", index=False)
    p_arm.to_csv(TABLES_DIR / "pelland_arms.csv", index=False)
    r_arm.to_csv(TABLES_DIR / "robinson_arms.csv", index=False)

    summary: dict[str, Any] = {
        "meta": {
            "pelland_r_emp": p_r_emp,
            "robinson_r_emp": r_r_emp,
            "pelland_duplicate_arm_rows": p_dups,
            "robinson_duplicate_arm_rows": r_dups,
            "pelland_control_rows": int(len(p_ctrl)),
            "equiv_bound_lnCVR": EQUIV_BOUND,
        },
        "primary": {"pelland": {}, "robinson": {}},
        "dose_regression": {},
        "hypotheses": {},
        "mean_variance_regression": {},
        "arm_buckets": {},
        "sensitivity": {"pelland": [], "robinson": []},
    }

    # 1. Primary contrasts
    for metric, vcol in [
        ("lnVR_post", "v_lnVR_post"),
        ("lnCVR_post", "v_lnCVR_post"),
        ("d_lnVR", "v_d_lnVR"),
        ("d_lnCVR", "v_d_lnCVR"),
        ("d_lnRR", "v_d_lnRR"),
    ]:
        summary["primary"]["pelland"][metric] = fit_clustered_meta(
            p_c[metric].to_numpy(), p_c[vcol].to_numpy(), p_c["study_id"].to_numpy()
        )
        summary["primary"]["robinson"][metric] = fit_clustered_meta(
            r_c[metric].to_numpy(), r_c[vcol].to_numpy(), r_c["study_id"].to_numpy()
        )

    # 2. Dose-difference meta-regressions (per +10 sets/wk; per -3 RIR)
    X_p_dose = np.column_stack([np.ones(len(p_c)), p_c["abs_delta_dose"].to_numpy() / 10.0])
    X_r_dose = np.column_stack([np.ones(len(r_c)), r_c["abs_delta_dose"].to_numpy() / 3.0])
    summary["dose_regression"]["pelland_d_lnCVR_per_10sets"] = fit_clustered_meta(
        p_c["d_lnCVR"].to_numpy(), p_c["v_d_lnCVR"].to_numpy(), p_c["study_id"].to_numpy(), X=X_p_dose, param_index=1
    )
    summary["dose_regression"]["robinson_d_lnCVR_per_3rir"] = fit_clustered_meta(
        r_c["d_lnCVR"].to_numpy(), r_c["v_d_lnCVR"].to_numpy(), r_c["study_id"].to_numpy(), X=X_r_dose, param_index=1
    )

    # 3. H1: Volume threshold (>=18 sets/wk vs <=15 sets/wk) + arm-level buckets & quadratic test
    p_cross18 = p_c[(p_c["dose_high"] >= 18) & (p_c["dose_low"] < 18)]
    p_le15 = p_c[p_c["dose_high"] <= 15]
    summary["hypotheses"]["H1_volume_cross_18"] = fit_clustered_meta(
        p_cross18["d_lnCVR"].to_numpy(), p_cross18["v_d_lnCVR"].to_numpy(), p_cross18["study_id"].to_numpy()
    )
    summary["hypotheses"]["H1_volume_within_le15"] = fit_clustered_meta(
        p_le15["d_lnCVR"].to_numpy(), p_le15["v_d_lnCVR"].to_numpy(), p_le15["study_id"].to_numpy()
    )
    # Quadratic test on arm-level lnCVR_paired
    s_c = (p_arm["sets.week.fractional"].to_numpy(dtype=float) - 12.0) / 10.0
    X_quad = np.column_stack([np.ones(len(p_arm)), s_c, s_c ** 2])
    summary["hypotheses"]["H1_arm_quad_term"] = fit_clustered_meta(
        p_arm["lnCVR_paired"].to_numpy(), p_arm["v_lnCVR_paired"].to_numpy(), p_arm["study_id"].to_numpy(), X=X_quad, param_index=2
    )

    # 4. H2: RIR mechanistic regimes
    r_fatigue = r_c[(r_c["dose_high"] <= 1.0) & (r_c["dose_low"] >= 2.0) & (r_c["dose_low"] <= 5.0)]
    r_strict_fail = r_c[(r_c["dose_high"] == 0.0) & (r_c["dose_low"] > 0.0)]
    r_stim_thresh = r_c[(r_c["dose_high"] <= 5.0) & (r_c["dose_low"] > 5.0)]
    summary["hypotheses"]["H2_rir_fatigue_0_1_vs_2_5"] = fit_clustered_meta(
        r_fatigue["d_lnCVR"].to_numpy(), r_fatigue["v_d_lnCVR"].to_numpy(), r_fatigue["study_id"].to_numpy()
    )
    summary["hypotheses"]["H2_rir_strict_0_vs_gt0"] = fit_clustered_meta(
        r_strict_fail["d_lnCVR"].to_numpy(), r_strict_fail["v_d_lnCVR"].to_numpy(), r_strict_fail["study_id"].to_numpy()
    )
    summary["hypotheses"]["H2_rir_stim_le5_vs_gt5"] = fit_clustered_meta(
        r_stim_thresh["d_lnCVR"].to_numpy(), r_stim_thresh["v_d_lnCVR"].to_numpy(), r_stim_thresh["study_id"].to_numpy()
    )

    # 5. H3: Swelling >=72h confounder in Pelland
    p_72 = p_c[p_c["swelling_safe_72h"]]
    p_not72 = p_c[~p_c["swelling_safe_72h"]]
    summary["hypotheses"]["H3_pelland_ge72h"] = fit_clustered_meta(
        p_72["d_lnCVR"].to_numpy(), p_72["v_d_lnCVR"].to_numpy(), p_72["study_id"].to_numpy()
    )
    summary["hypotheses"]["H3_pelland_lt72h_or_NR"] = fit_clustered_meta(
        p_not72["d_lnCVR"].to_numpy(), p_not72["v_d_lnCVR"].to_numpy(), p_not72["study_id"].to_numpy()
    )
    X_swel = np.column_stack([np.ones(len(p_c)), p_c["swelling_safe_72h"].astype(float).to_numpy()])
    summary["hypotheses"]["H3_pelland_72h_diff"] = fit_clustered_meta(
        p_c["d_lnCVR"].to_numpy(), p_c["v_d_lnCVR"].to_numpy(), p_c["study_id"].to_numpy(), X=X_swel, param_index=1
    )

    # 6. H4: Training status moderation (Trained vs Untrained)
    for ds_name, df_c in [("pelland", p_c), ("robinson", r_c)]:
        tr = df_c[df_c["train_status"] == "trained"]
        un = df_c[df_c["train_status"] == "untrained"]
        summary["hypotheses"][f"H4_{ds_name}_trained"] = fit_clustered_meta(
            tr["d_lnCVR"].to_numpy(), tr["v_d_lnCVR"].to_numpy(), tr["study_id"].to_numpy()
        )
        summary["hypotheses"][f"H4_{ds_name}_untrained"] = fit_clustered_meta(
            un["d_lnCVR"].to_numpy(), un["v_d_lnCVR"].to_numpy(), un["study_id"].to_numpy()
        )
        X_tr = np.column_stack([np.ones(len(df_c)), (df_c["train_status"] == "trained").astype(float).to_numpy()])
        summary["hypotheses"][f"H4_{ds_name}_trained_minus_untrained"] = fit_clustered_meta(
            df_c["d_lnCVR"].to_numpy(), df_c["v_d_lnCVR"].to_numpy(), df_c["study_id"].to_numpy(), X=X_tr, param_index=1
        )

    # 7. Arm-based mean-variance regressions
    summary["mean_variance_regression"]["pelland_per_10sets"] = arm_mean_variance_regression(
        p_act, "sets.week.fractional", 10.0
    )
    summary["mean_variance_regression"]["robinson_per_3rir"] = arm_mean_variance_regression(
        r_act, "avg.rir", -3.0  # negative so positive beta = closer to failure widens SD
    )

    # 8. Arm-level regime buckets for plotting & tables
    p_bins = [
        ("<=5", p_arm["sets.week.fractional"] <= 5),
        ("6-15", (p_arm["sets.week.fractional"] > 5) & (p_arm["sets.week.fractional"] <= 15)),
        ("16-17", (p_arm["sets.week.fractional"] > 15) & (p_arm["sets.week.fractional"] < 18)),
        (">=18", p_arm["sets.week.fractional"] >= 18),
    ]
    summary["arm_buckets"]["pelland"] = []
    for label, mask in p_bins:
        sub = p_arm[mask]
        summary["arm_buckets"]["pelland"].append(
            {
                "bucket": label,
                "lnRR": fit_clustered_meta(sub["lnRR_paired"].to_numpy(), sub["v_lnRR_paired"].to_numpy(), sub["study_id"].to_numpy()),
                "lnCVR": fit_clustered_meta(sub["lnCVR_paired"].to_numpy(), sub["v_lnCVR_paired"].to_numpy(), sub["study_id"].to_numpy()),
            }
        )

    r_bins = [
        ("0 RIR", r_arm["avg.rir"] == 0),
        ("0.1-2 RIR", (r_arm["avg.rir"] > 0) & (r_arm["avg.rir"] <= 2)),
        ("2.1-5 RIR", (r_arm["avg.rir"] > 2) & (r_arm["avg.rir"] <= 5)),
        ("5.1-10 RIR", (r_arm["avg.rir"] > 5) & (r_arm["avg.rir"] <= 10)),
        (">10 RIR", r_arm["avg.rir"] > 10),
    ]
    summary["arm_buckets"]["robinson"] = []
    for label, mask in r_bins:
        sub = r_arm[mask]
        summary["arm_buckets"]["robinson"].append(
            {
                "bucket": label,
                "lnRR": fit_clustered_meta(sub["lnRR_paired"].to_numpy(), sub["v_lnRR_paired"].to_numpy(), sub["study_id"].to_numpy()),
                "lnCVR": fit_clustered_meta(sub["lnCVR_paired"].to_numpy(), sub["v_lnCVR_paired"].to_numpy(), sub["study_id"].to_numpy()),
            }
        )

    # 9. Sensitivity / Mini-multiverse (d_lnCVR)
    p_specs = [
        ("Primary (All active, r=emp)", p_c),
        ("Between-subject only", p_c[p_c["design"] == "between"]),
        ("Whole-muscle imaging only", p_c[p_c["whole_muscle"]]),
        (">=72h post-session only", p_c[p_c["swelling_safe_72h"]]),
        ("Trained only", p_c[p_c["train_status"] == "trained"]),
        ("Untrained only", p_c[p_c["train_status"] == "untrained"]),
    ]
    for label, sub in p_specs:
        res = fit_clustered_meta(sub["d_lnCVR"].to_numpy(), sub["v_d_lnCVR"].to_numpy(), sub["study_id"].to_numpy())
        summary["sensitivity"]["pelland"].append({"spec": label, **res})

    for col, lbl in [("sets.week.direct", "Direct sets only"), ("sets.week.all", "Total (all) sets")]:
        c_alt, _ = build_contrasts(p_act[p_act[col] > 0], col, True, "design")
        res = fit_clustered_meta(c_alt["d_lnCVR"].to_numpy(), c_alt["v_d_lnCVR"].to_numpy(), c_alt["study_id"].to_numpy())
        summary["sensitivity"]["pelland"].append({"spec": lbl, **res})

    for r_val in [0.50, 0.70, 0.85, 0.95]:
        c_r, _ = build_contrasts(p_act, "sets.week.fractional", True, "design", r_override=r_val)
        res = fit_clustered_meta(c_r["d_lnCVR"].to_numpy(), c_r["v_d_lnCVR"].to_numpy(), c_r["study_id"].to_numpy())
        summary["sensitivity"]["pelland"].append({"spec": f"r = {r_val:.2f}", **res})

    r_specs = [
        ("Primary (All active, r=emp)", r_c),
        ("Between-subject only", r_c[r_c["design"] == "between"]),
        ("Whole-muscle imaging only", r_c[r_c["whole_muscle"]]),
        ("Set-equated only", r_c[r_c["set_rep_equated"] == "set"]),
        ("Rep-equated only", r_c[r_c["set_rep_equated"] == "rep"]),
        ("Trained only", r_c[r_c["train_status"] == "trained"]),
        ("Untrained only", r_c[r_c["train_status"] == "untrained"]),
    ]
    for label, sub in r_specs:
        res = fit_clustered_meta(sub["d_lnCVR"].to_numpy(), sub["v_d_lnCVR"].to_numpy(), sub["study_id"].to_numpy())
        summary["sensitivity"]["robinson"].append({"spec": label, **res})

    for r_val in [0.50, 0.70, 0.85, 0.95]:
        c_r, _ = build_contrasts(r_act, "avg.rir", False, "within.between.design", r_override=r_val)
        res = fit_clustered_meta(c_r["d_lnCVR"].to_numpy(), c_r["v_d_lnCVR"].to_numpy(), c_r["study_id"].to_numpy())
        summary["sensitivity"]["robinson"].append({"spec": f"r = {r_val:.2f}", **res})

    summary["loso"] = {
        "pelland_d_lnCVR": run_loso(p_c, "d_lnCVR", "v_d_lnCVR"),
        "robinson_d_lnCVR": run_loso(r_c, "d_lnCVR", "v_d_lnCVR"),
    }

    pd.DataFrame(summary["sensitivity"]["pelland"]).to_csv(TABLES_DIR / "sensitivity_pelland.csv", index=False)
    pd.DataFrame(summary["sensitivity"]["robinson"]).to_csv(TABLES_DIR / "sensitivity_robinson.csv", index=False)

    with open(SUMMARY_JSON, "w") as f:
        json.dump(summary, f, indent=2)

    # Print crisp console digest
    print("=== ANALYSIS COMPLETE ===")
    print(f"Empirical pre-post r: Pelland={p_r_emp:.3f}, Robinson={r_r_emp:.3f}")
    print(f"Duplicate (study, measure, group) rows: Pelland={p_dups}, Robinson={r_dups}")
    for ds in ["pelland", "robinson"]:
        print(f"\n--- PRIMARY CONTRASTS: {ds.upper()} ---")
        for m, res in summary["primary"][ds].items():
            print(
                f"  {m:11s}: est={res['est']:+.4f} (95% CI [{res['ci_low']:+.4f}, {res['ci_high']:+.4f}]), "
                f"p={res['p_value']:.4f}, J={res['J']}, k={res['k']}, {res['equiv']}"
            )
    print("\n--- HYPOTHESIS TESTS (d_lnCVR) ---")
    for k_h, res in summary["hypotheses"].items():
        print(
            f"  {k_h:34s}: est={res['est']:+.4f} [{res['ci_low']:+.4f}, {res['ci_high']:+.4f}], "
            f"p={res['p_value']:.4f}, J={res['J']}, k={res['k']}"
        )
    print("\n--- MEAN-VARIANCE REGRESSION (within study-measure FE) ---")
    for k_mv, mv in summary["mean_variance_regression"].items():
        b_m = mv["beta_ln_mean_post"]
        b_d = mv["beta_dose_per_unit"]
        print(
            f"  {k_mv:20s}: beta_lnMean={b_m['est']:+.3f} [{b_m['ci_low']:+.3f}, {b_m['ci_high']:+.3f}], "
            f"beta_dose={b_d['est']:+.4f} [{b_d['ci_low']:+.4f}, {b_d['ci_high']:+.4f}] (p={b_d['p_value']:.4f}), J={mv['J_studies']}"
        )
    print("\n--- LOSO BOUNDS (d_lnCVR) ---")
    for k_l, l in summary["loso"].items():
        print(f"  {k_l}: [{l['min_est']:+.4f} (drop {l['min_dropped']}), {l['max_est']:+.4f} (drop {l['max_dropped']})]")


if __name__ == "__main__":
    main()
