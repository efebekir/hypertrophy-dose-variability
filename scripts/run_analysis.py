"""Secondary meta-analysis of variation (lnVR / lnCVR) on muscle hypertrophy across two open datasets."""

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

SWEL_72H_VALUES = {"72", "≥72", ">=72", "72-120", "168"}
VALID_DESIGNS = {"between", "within", "mixed"}


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    mask = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    v, w = values[mask], weights[mask]
    if len(v) == 0:
        return float("nan")
    order = np.argsort(v)
    v, w = v[order], w[order]
    cum = np.cumsum(w) / np.sum(w)
    return float(v[np.searchsorted(cum, 0.5)])


def implied_excess_sd_ir_pct(cv_pre: float, upper_bound_d_lnvr: float) -> float:
    """Implied excess SD_IR (% baseline size) = sqrt(SD_IR,hi^2 - SD_IR,lo^2) at Delta-lnVR upper bound U."""
    if not (np.isfinite(cv_pre) and np.isfinite(upper_bound_d_lnvr)):
        return float("nan")
    val = np.exp(2.0 * upper_bound_d_lnvr) - 1.0
    if val <= 0.0:
        return 0.0
    return float(cv_pre * np.sqrt(val) * 100.0)


def classify_outcome_dim(measure: str, whole_muscle: bool) -> str:
    if not whole_muscle:
        return "fiber_CSA"
    m = str(measure).lower()
    if any(k in m for k in ["thickness", " mt", "mt ", "(mt)"]):
        return "1D_thickness"
    if any(k in m for k in ["csa", "cross sectional", "cross-sectional", "volume", "vol"]):
        return "2D_CSA_or_3D_vol"
    return "1D_thickness"


def _sym_sqrt(A: np.ndarray) -> np.ndarray:
    vals, vecs = np.linalg.eigh(0.5 * (A + A.T))
    vals = np.maximum(vals, 0.0)
    return (vecs * np.sqrt(vals)) @ vecs.T


def _sym_inv_sqrt(A: np.ndarray, tol: float = 1e-10) -> np.ndarray:
    vals, vecs = np.linalg.eigh(0.5 * (A + A.T))
    inv_sqrt = np.where(vals > tol, 1.0 / np.sqrt(np.maximum(vals, tol)), 0.0)
    return (vecs * inv_sqrt) @ vecs.T


def build_sampling_blocks(
    v: np.ndarray,
    clusters: np.ndarray,
    rho: float = 0.6,
    shared_keys: np.ndarray | None = None,
    shared_cov: np.ndarray | None = None,
) -> tuple[list[np.ndarray], list[np.ndarray]]:
    uniq = np.unique(clusters)
    blocks = [np.where(clusters == c)[0] for c in uniq]
    S_blocks: list[np.ndarray] = []
    for idx in blocks:
        vi = v[idx]
        m = len(idx)
        sd = np.sqrt(vi)
        S = rho * np.outer(sd, sd)
        np.fill_diagonal(S, vi)
        if shared_keys is not None and shared_cov is not None:
            keys_i = shared_keys[idx]
            scov_i = shared_cov[idx]
            for a in range(m):
                for b in range(a + 1, m):
                    if keys_i[a] == keys_i[b]:
                        cov_ab = float(min(scov_i[a], scov_i[b]))
                        max_cov = 0.99 * float(np.sqrt(vi[a] * vi[b]))
                        cov_ab = min(cov_ab, max_cov)
                        S[a, b] = cov_ab
                        S[b, a] = cov_ab
        vals, vecs = np.linalg.eigh(0.5 * (S + S.T))
        if np.min(vals) < 1e-10:
            vals = np.maximum(vals, 1e-10)
            S = (vecs * vals) @ vecs.T
        S_blocks.append(S)
    return blocks, S_blocks


def fit_clustered_meta(
    y: np.ndarray,
    v: np.ndarray,
    clusters: np.ndarray,
    X: np.ndarray | None = None,
    rho: float = 0.6,
    param_index: int = 0,
    shared_keys: np.ndarray | None = None,
    shared_cov: np.ndarray | None = None,
) -> dict[str, Any]:
    """CHE-REML meta-analysis with Bell-McCaffrey CR2 SEs and Satterthwaite df."""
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
    if shared_keys is not None:
        shared_keys = np.asarray(shared_keys)[valid]
    if shared_cov is not None:
        shared_cov = np.asarray(shared_cov, dtype=float)[valid]

    k = len(y)
    p = X.shape[1]
    J = len(np.unique(clusters))

    if k < p + 1 or J < 2:
        return {
            "k": int(k), "J": int(J), "df_satt": float("nan"),
            "est": float("nan"), "se": float("nan"),
            "ci_low": float("nan"), "ci_high": float("nan"),
            "p_value": float("nan"),
            "tau2_study": float("nan"), "tau2_within": float("nan"),
            "tau_total": float("nan"), "I2_total": float("nan"),
            "pi_low": float("nan"), "pi_high": float("nan"),
            "converged": False,
        }

    blocks, S_blocks = build_sampling_blocks(v, clusters, rho=rho, shared_keys=shared_keys, shared_cov=shared_cov)

    def build_V_blocks(tau2_s: float, tau2_w: float) -> list[np.ndarray]:
        return [S_b + tau2_s * np.ones(S_b.shape) + tau2_w * np.eye(S_b.shape[0]) for S_b in S_blocks]

    def neg_reml(params: np.ndarray) -> float:
        tau2_s = float(np.exp(np.clip(params[0], -23.0, 2.0)))
        tau2_w = float(np.exp(np.clip(params[1], -23.0, 2.0)))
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
            XtWX += Xi.T @ V_inv @ Xi
            XtWy += Xi.T @ V_inv @ y[idx]
        sign_x, ld_x = np.linalg.slogdet(XtWX)
        if sign_x <= 0:
            return 1e12
        beta = np.linalg.solve(XtWX, XtWy)
        quad = sum(float((y[idx] - X[idx] @ beta).T @ V_inv @ (y[idx] - X[idx] @ beta)) for idx, V_inv in zip(blocks, V_invs))
        return 0.5 * (logdet_V + ld_x + quad)

    best_res = None
    for x0 in [np.array([-10.0, -10.0]), np.array([-4.0, -6.0]), np.array([-6.0, -4.0])]:
        res = optimize.minimize(neg_reml, x0=x0, method="L-BFGS-B", bounds=[(-23.0, 2.0), (-23.0, 2.0)])
        if res.success and (best_res is None or res.fun < best_res.fun):
            best_res = res
    if best_res is None or not best_res.success:
        res_p = optimize.minimize(neg_reml, x0=np.array([-6.0, -6.0]), method="Powell", bounds=[(-23.0, 2.0), (-23.0, 2.0)])
        if res_p.success:
            best_res = res_p

    if best_res is None or not best_res.success:
        raise RuntimeError(f"REML failed to converge (k={k}, J={J}, p={p})")

    tau2_s = float(np.exp(best_res.x[0]))
    tau2_w = float(np.exp(best_res.x[1]))
    if tau2_s < 1e-8:
        tau2_s = 0.0
    if tau2_w < 1e-8:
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

    M = np.linalg.inv(XtWX)
    beta = M @ XtWy

    c_vec = np.zeros(p)
    c_vec[param_index] = 1.0
    cM = c_vec @ M

    meat = np.zeros((p, p))
    LX_list: list[np.ndarray] = []
    LVL_diag = np.zeros(J)
    for j, (idx, V_b, W_b) in enumerate(zip(blocks, V_list, V_invs)):
        Xi = X[idx]
        ei = y[idx] - Xi @ beta
        U_j = _sym_sqrt(V_b)
        U_j_inv = _sym_inv_sqrt(V_b)
        P_jj = V_b - Xi @ M @ Xi.T
        A_j = U_j @ _sym_inv_sqrt(U_j_inv @ P_jj @ U_j_inv) @ U_j_inv
        u_j = Xi.T @ W_b @ (A_j @ ei)
        meat += np.outer(u_j, u_j)
        L_j = cM @ Xi.T @ W_b @ A_j
        LX_list.append(L_j @ Xi)
        LVL_diag[j] = float(L_j @ V_b @ L_j)

    cov_cr2 = M @ meat @ M
    est = float(beta[param_index])
    se = float(np.sqrt(max(cov_cr2[param_index, param_index], 1e-16)))
    LX_mat = np.vstack(LX_list)
    G = np.diag(LVL_diag) - (LX_mat @ M @ LX_mat.T)
    df_satt = float(max((float(np.trace(G)) ** 2) / max(float(np.sum(G * G)), 1e-16), 1.0))

    t95 = float(stats.t.ppf(0.975, df=df_satt))
    ci_low, ci_high = est - t95 * se, est + t95 * se
    p_val = float(2.0 * (1.0 - stats.t.cdf(abs(est / se), df=df_satt)))

    tau2_tot = tau2_s + tau2_w
    w_typ = 1.0 / v
    s2_typ = float((k - 1) * np.sum(w_typ) / max(np.sum(w_typ) ** 2 - np.sum(w_typ ** 2), 1e-16))
    i2_tot = float(100.0 * tau2_tot / (tau2_tot + s2_typ)) if (tau2_tot + s2_typ) > 0 else 0.0
    pi_half = t95 * float(np.sqrt(se ** 2 + tau2_tot))

    return {
        "k": int(k), "J": int(J), "df_satt": df_satt,
        "est": est, "se": se, "ci_low": ci_low, "ci_high": ci_high, "p_value": p_val,
        "tau2_study": tau2_s, "tau2_within": tau2_w, "tau_total": float(np.sqrt(tau2_tot)),
        "I2_total": i2_tot, "pi_low": est - pi_half, "pi_high": est + pi_half,
        "converged": True,
    }


def load_pelland() -> tuple[pd.DataFrame, pd.DataFrame, float]:
    df = pd.read_excel(PELLAND_XLSX, sheet_name="Data")
    hyp = df[df["outcome"] == "Hypertrophy"].copy()

    hyp["pre.sd"] = hyp["pre.sd"].where(hyp["pre.sd"].notna(), hyp["pre.se"] * np.sqrt(hyp["n"]))
    hyp["post.sd"] = hyp["post.sd"].where(hyp["post.sd"].notna(), hyp["post.se"] * np.sqrt(hyp["n"]))

    # Completeness filter FIRST, then compute empirical r_emp
    complete = (
        (hyp["n"] > 2) & (hyp["pre.mean"] > 0) & (hyp["post.mean"] > 0)
        & (hyp["pre.sd"] > 0) & (hyp["post.sd"] > 0)
    )
    hyp = hyp[complete].copy()

    # For direct change-score SD ratio (lnVR_delta), use strictly reported delta.sd (matching load_robinson)
    hyp["delta_sd_rec"] = hyp["delta.sd"].copy()

    # For empirical r_emp back-calculation: priority delta.sd -> delta.se -> delta.ci -> delta.t.value (never censored delta.p.value)
    delta_se = hyp["delta.se"].copy()
    if "delta.ci.upper" in hyp.columns and "delta.ci.lower" in hyp.columns:
        t_crit_ci = 2.0 * stats.t.ppf(0.975, df=hyp["n"] - 1)
        delta_se = delta_se.where(delta_se.notna(), (hyp["delta.ci.upper"] - hyp["delta.ci.lower"]) / t_crit_ci)
    delta_t = hyp["delta.t.value"].copy()
    num = hyp["delta.mean"].where(hyp["delta.mean"].notna(), hyp["post.mean"] - hyp["pre.mean"])
    delta_se = delta_se.where(delta_se.notna(), np.abs(num / delta_t))
    delta_sd_for_r = hyp["delta.sd"].where(hyp["delta.sd"].notna(), delta_se * np.sqrt(hyp["n"]))

    ri = (hyp["pre.sd"] ** 2 + hyp["post.sd"] ** 2 - delta_sd_for_r ** 2) / (2.0 * hyp["pre.sd"] * hyp["post.sd"])
    ri = ri.where((ri > -1.0) & (ri < 1.0))
    r_emp = weighted_median(ri.to_numpy(dtype=float), hyp["n"].to_numpy(dtype=float))
    hyp["ri_row_wins"] = ri.clip(0.0, 0.95).fillna(r_emp)
    hyp["ri_emp"] = r_emp

    designs = set(hyp["design"].astype(str).str.strip().str.lower().unique())
    assert designs.issubset(VALID_DESIGNS), f"Unexpected design labels in Pelland: {designs}"

    hrs = hyp["hypertrophy.measure.hours"].astype(str).str.strip()
    hyp["swelling_safe_72h"] = hrs.isin(SWEL_72H_VALUES)
    hyp["swelling_not_reported"] = hrs.str.lower().isin(["not reported", "nan", "none", ""])
    hyp["whole_muscle"] = hyp["hyp.whole.or.fiber"].astype(str).str.strip().str.lower() == "whole"
    hyp["outcome_dim"] = [classify_outcome_dim(m, w) for m, w in zip(hyp["measure"], hyp["whole_muscle"])]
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

    complete = (
        (hyp["n"] > 2) & (hyp["pre.mean"] > 0) & (hyp["post.mean"] > 0)
        & (hyp["pre.sd"] > 0) & (hyp["post.sd"] > 0)
    )
    hyp = hyp[complete].copy()
    hyp["delta_sd_rec"] = hyp["delta.sd"].copy()

    ri = (hyp["pre.sd"] ** 2 + hyp["post.sd"] ** 2 - hyp["delta_sd_rec"] ** 2) / (2.0 * hyp["pre.sd"] * hyp["post.sd"])
    ri = ri.where((ri > -1.0) & (ri < 1.0))
    r_emp = weighted_median(ri.to_numpy(dtype=float), hyp["n"].to_numpy(dtype=float))
    hyp["ri_row_wins"] = ri.clip(0.0, 0.95).fillna(r_emp)
    hyp["ri_emp"] = r_emp

    designs = set(hyp["within.between.design"].astype(str).str.strip().str.lower().unique())
    assert designs.issubset(VALID_DESIGNS), f"Unexpected design labels in Robinson: {designs}"

    m_low = hyp["measure"].astype(str).str.lower()
    hyp["whole_muscle"] = ~(m_low.str.contains("biopsy") | m_low.str.contains("biospy") | m_low.str.contains("fiber"))
    hyp["outcome_dim"] = [classify_outcome_dim(m, w) for m, w in zip(hyp["measure"], hyp["whole_muscle"])]
    hyp["study_id"] = hyp["study"].astype(str)
    hyp["study_label"] = hyp["author.year"].astype(str).str.strip()
    return hyp, r_emp


def compute_arm_effects(df: pd.DataFrame, r_col: str = "ri_emp", r_override: float | None = None) -> pd.DataFrame:
    out = df.copy()
    r = r_override if r_override is not None else out[r_col].to_numpy(dtype=float)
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


def _contrast_row(
    st: str, meas: str, hi: dict, lo: dict, dose_col: str, design_col: str,
    r_col: str = "ri_emp", r_override: float | None = None, r_limb: float = 0.0,
) -> dict[str, Any]:
    n1, n2 = float(hi["n"]), float(lo["n"])
    m1_pre, m2_pre = float(hi["pre.mean"]), float(lo["pre.mean"])
    m1_post, m2_post = float(hi["post.mean"]), float(lo["post.mean"])
    s1_pre, s2_pre = float(hi["pre.sd"]), float(lo["pre.sd"])
    s1_post, s2_post = float(hi["post.sd"]), float(lo["post.sd"])
    cv1_pre, cv2_pre = s1_pre / m1_pre, s2_pre / m2_pre
    cv1_post, cv2_post = s1_post / m1_post, s2_post / m2_post
    r1 = r_override if r_override is not None else float(hi[r_col])
    r2 = r_override if r_override is not None else float(lo[r_col])

    design_str = str(hi[design_col]).strip().lower()
    is_within = design_str in {"within", "mixed"}
    sd_mult = (1.0 - r_limb ** 2) if (is_within and r_limb > 0) else 1.0
    m_mult = (1.0 - r_limb) if (is_within and r_limb > 0) else 1.0

    bc = 1.0 / (2.0 * (n1 - 1.0)) - 1.0 / (2.0 * (n2 - 1.0))
    lnVR_post = np.log(s1_post / s2_post) + bc
    v_lnVR_post = sd_mult * (1.0 / (2.0 * (n1 - 1.0)) + 1.0 / (2.0 * (n2 - 1.0)))
    cov_ref_lnVR_post = sd_mult * (1.0 / (2.0 * (n2 - 1.0)))

    lnCVR_post = np.log(cv1_post / cv2_post) + bc
    v_lnCVR_post = m_mult * (cv1_post ** 2 / n1 + cv2_post ** 2 / n2) + v_lnVR_post
    cov_ref_lnCVR_post = m_mult * (cv2_post ** 2 / n2) + cov_ref_lnVR_post

    lnVR_pre = np.log(s1_pre / s2_pre) + bc
    v_lnVR_pre = v_lnVR_post
    cov_ref_lnVR_pre = cov_ref_lnVR_post
    lnCVR_pre = np.log(cv1_pre / cv2_pre) + bc
    v_lnCVR_pre = m_mult * (cv1_pre ** 2 / n1 + cv2_pre ** 2 / n2) + v_lnVR_pre
    cov_ref_lnCVR_pre = m_mult * (cv2_pre ** 2 / n2) + cov_ref_lnVR_pre

    d_lnVR = lnVR_post - lnVR_pre
    v_d_lnVR = sd_mult * ((1.0 - r1 ** 2) / (n1 - 1.0) + (1.0 - r2 ** 2) / (n2 - 1.0))
    cov_ref_d_lnVR = sd_mult * ((1.0 - r2 ** 2) / (n2 - 1.0))

    v_rr1 = (cv1_pre ** 2 + cv1_post ** 2 - 2.0 * r1 * cv1_pre * cv1_post) / n1
    v_rr2 = (cv2_pre ** 2 + cv2_post ** 2 - 2.0 * r2 * cv2_pre * cv2_post) / n2
    d_lnRR = np.log(m1_post / m1_pre) - np.log(m2_post / m2_pre)
    v_d_lnRR = m_mult * (v_rr1 + v_rr2)
    cov_ref_d_lnRR = m_mult * v_rr2

    d_lnCVR = lnCVR_post - lnCVR_pre
    v_d_lnCVR = v_d_lnRR + v_d_lnVR
    cov_ref_d_lnCVR = cov_ref_d_lnRR + cov_ref_d_lnVR

    dsd1 = float(hi.get("delta_sd_rec", np.nan))
    dsd2 = float(lo.get("delta_sd_rec", np.nan))
    if np.isfinite(dsd1) and np.isfinite(dsd2) and dsd1 > 0 and dsd2 > 0:
        lnVR_delta = np.log(dsd1 / dsd2) + bc
        v_lnVR_delta = sd_mult * (1.0 / (2.0 * (n1 - 1.0)) + 1.0 / (2.0 * (n2 - 1.0)))
    else:
        lnVR_delta, v_lnVR_delta = float("nan"), float("nan")

    return {
        "study_id": st,
        "study_label": hi["study_label"],
        "measure": meas,
        "outcome_dim": hi["outcome_dim"],
        "shared_ref_key": f"{st}||{meas}||{lo['group']}",
        "design": design_str,
        "train_status": str(hi["train.status"]).strip().lower(),
        "whole_muscle": bool(hi["whole_muscle"]),
        "swelling_safe_72h": bool(hi.get("swelling_safe_72h", False)),
        "swelling_not_reported": bool(hi.get("swelling_not_reported", True)),
        "set_rep_equated": str(hi.get("set.rep.equated", "")).strip().lower(),
        "weeks": float(hi["weeks"]),
        "dose_high": float(hi[dose_col]),
        "dose_low": float(lo[dose_col]),
        "abs_delta_dose": abs(float(hi[dose_col]) - float(lo[dose_col])),
        "n_high": n1, "n_low": n2,
        "lnVR_post": lnVR_post, "v_lnVR_post": v_lnVR_post, "cov_ref_lnVR_post": cov_ref_lnVR_post,
        "lnCVR_post": lnCVR_post, "v_lnCVR_post": v_lnCVR_post, "cov_ref_lnCVR_post": cov_ref_lnCVR_post,
        "lnVR_pre": lnVR_pre, "v_lnVR_pre": v_lnVR_pre, "cov_ref_lnVR_pre": cov_ref_lnVR_pre,
        "lnCVR_pre": lnCVR_pre, "v_lnCVR_pre": v_lnCVR_pre, "cov_ref_lnCVR_pre": cov_ref_lnCVR_pre,
        "d_lnVR": d_lnVR, "v_d_lnVR": v_d_lnVR, "cov_ref_d_lnVR": cov_ref_d_lnVR,
        "d_lnCVR": d_lnCVR, "v_d_lnCVR": v_d_lnCVR, "cov_ref_d_lnCVR": cov_ref_d_lnCVR,
        "d_lnRR": d_lnRR, "v_d_lnRR": v_d_lnRR, "cov_ref_d_lnRR": cov_ref_d_lnRR,
        "lnVR_delta": lnVR_delta, "v_lnVR_delta": v_lnVR_delta,
    }


def build_common_ref_contrasts(
    df: pd.DataFrame, dose_col: str, higher_is_more_dose: bool, design_col: str,
    r_col: str = "ri_emp", r_override: float | None = None, r_limb: float = 0.0,
) -> tuple[pd.DataFrame, int]:
    dup_count = int(df.duplicated(subset=["study_id", "measure", "group"]).sum())
    rows = []
    for (st, meas), g in df.groupby(["study_id", "measure"], sort=False):
        g_arms = g.drop_duplicates(subset=["group"]).copy()
        if g_arms[dose_col].nunique() < 2:
            continue
        g_arms["_n_neg"] = -g_arms["n"].astype(float)
        asc = True if higher_is_more_dose else False
        g_sorted = g_arms.sort_values([dose_col, "_n_neg", "group"], ascending=[asc, True, True])
        ref = g_sorted.iloc[0].drop("_n_neg").to_dict()
        ref_dose = float(ref[dose_col])
        for _, arm_s in g_sorted.iloc[1:].iterrows():
            arm = arm_s.drop("_n_neg").to_dict()
            if float(arm[dose_col]) == ref_dose:
                continue
            rows.append(_contrast_row(st, meas, arm, ref, dose_col, design_col, r_col=r_col, r_override=r_override, r_limb=r_limb))
    return pd.DataFrame(rows), dup_count


def build_extreme_contrasts(
    df: pd.DataFrame, dose_col: str, higher_is_more_dose: bool, design_col: str,
    r_col: str = "ri_emp", r_override: float | None = None, r_limb: float = 0.0,
) -> pd.DataFrame:
    rows = []
    for (st, meas), g in df.groupby(["study_id", "measure"], sort=False):
        g_arms = g.drop_duplicates(subset=["group"]).copy()
        if g_arms[dose_col].nunique() < 2:
            continue
        g_arms["_n_neg"] = -g_arms["n"].astype(float)
        if higher_is_more_dose:
            hi = g_arms.sort_values([dose_col, "_n_neg", "group"], ascending=[False, True, True]).iloc[0].drop("_n_neg").to_dict()
            lo = g_arms.sort_values([dose_col, "_n_neg", "group"], ascending=[True, True, True]).iloc[0].drop("_n_neg").to_dict()
        else:
            hi = g_arms.sort_values([dose_col, "_n_neg", "group"], ascending=[True, True, True]).iloc[0].drop("_n_neg").to_dict()
            lo = g_arms.sort_values([dose_col, "_n_neg", "group"], ascending=[False, True, True]).iloc[0].drop("_n_neg").to_dict()
        rows.append(_contrast_row(st, meas, hi, lo, dose_col, design_col, r_col=r_col, r_override=r_override, r_limb=r_limb))
    return pd.DataFrame(rows)


def build_direct_rir_fatigue_pairs(df: pd.DataFrame) -> pd.DataFrame:
    """Direct 0-1 RIR vs 2-5 RIR arm pairs within each study-measure (avoids lowest-dose reference exclusion)."""
    rows = []
    for (st, meas), g in df.groupby(["study_id", "measure"], sort=False):
        g_arms = g.drop_duplicates(subset=["group"]).to_dict("records")
        for a, b in combinations(g_arms, 2):
            ra, rb = float(a["avg.rir"]), float(b["avg.rir"])
            hi, lo = (a, b) if ra < rb else (b, a)
            if float(hi["avg.rir"]) <= 1.0 and 2.0 <= float(lo["avg.rir"]) <= 5.0:
                rows.append(_contrast_row(st, meas, hi, lo, "avg.rir", "within.between.design"))
    return pd.DataFrame(rows)


def arm_mean_variance_regression(df: pd.DataFrame, dose_col: str, dose_scale: float) -> dict[str, Any]:
    """Explicit-dummy study-measure FE WLS of bias-corrected ln(s_post) with valid CR2 + Satterthwaite df."""
    d = df.copy()
    d["cluster_sm"] = d["study_id"].astype(str) + "||" + d["measure"].astype(str)
    dose_nuniq = d.groupby("cluster_sm")[dose_col].transform("nunique")
    d = d[dose_nuniq >= 2].copy().reset_index(drop=True)

    n = d["n"].astype(float)
    bc = 1.0 / (2.0 * (n - 1.0))
    y = (np.log(d["post.sd"]) + bc).to_numpy(dtype=float)
    x_mpost = np.log(d["post.mean"]).to_numpy(dtype=float)
    x_spre = (np.log(d["pre.sd"]) + bc).to_numpy(dtype=float)
    x_mpre = np.log(d["pre.mean"]).to_numpy(dtype=float)
    x_dose = (d[dose_col].astype(float) / dose_scale).to_numpy(dtype=float)
    w = (2.0 * (n - 1.0)).to_numpy(dtype=float)
    v = 1.0 / w

    dummies = pd.get_dummies(d["cluster_sm"], drop_first=False, dtype=float).to_numpy()
    X = np.column_stack([x_mpost, x_spre, x_mpre, x_dose, dummies])
    clusters = d["study_id"].to_numpy()
    uniq = np.unique(clusters)
    J = len(uniq)
    p = X.shape[1]
    blocks = [np.where(clusters == c)[0] for c in uniq]

    M = np.linalg.inv((X * w[:, None]).T @ X)
    beta = M @ ((X * w[:, None]).T @ y)

    def cr2_param(idx_p: int) -> dict[str, float]:
        c_vec = np.zeros(p)
        c_vec[idx_p] = 1.0
        cM = c_vec @ M
        meat = np.zeros((p, p))
        LX_list = []
        LVL_diag = np.zeros(J)
        for j, idx in enumerate(blocks):
            Xi, yi, vi = X[idx], y[idx], v[idx]
            V_b = np.diag(vi)
            W_b = np.diag(1.0 / vi)
            ei = yi - Xi @ beta
            U_j = np.diag(np.sqrt(vi))
            U_j_inv = np.diag(1.0 / np.sqrt(vi))
            P_jj = V_b - Xi @ M @ Xi.T
            A_j = U_j @ _sym_inv_sqrt(U_j_inv @ P_jj @ U_j_inv) @ U_j_inv
            u_j = Xi.T @ W_b @ (A_j @ ei)
            meat += np.outer(u_j, u_j)
            L_j = cM @ Xi.T @ W_b @ A_j
            LX_list.append(L_j @ Xi)
            LVL_diag[j] = float(L_j @ V_b @ L_j)
        cov = M @ meat @ M
        est = float(beta[idx_p])
        se = float(np.sqrt(max(cov[idx_p, idx_p], 1e-16)))
        LX_mat = np.vstack(LX_list)
        G = np.diag(LVL_diag) - (LX_mat @ M @ LX_mat.T)
        df_s = float(max((float(np.trace(G)) ** 2) / max(float(np.sum(G * G)), 1e-16), 1.0))
        t95 = float(stats.t.ppf(0.975, df=df_s))
        return {
            "est": est, "se": se, "df_satt": df_s,
            "ci_low": est - t95 * se, "ci_high": est + t95 * se,
            "p_value": float(2.0 * (1.0 - stats.t.cdf(abs(est / se), df=df_s))),
        }

    return {
        "k_arms": int(len(d)), "J_studies": int(J),
        "beta_ln_mean_post": cr2_param(0),
        "beta_ln_sd_pre": cr2_param(1),
        "beta_dose_per_unit": cr2_param(3),
        "dose_scale": dose_scale,
    }


def fit_c(df_c: pd.DataFrame, y_col: str, v_col: str, cov_col: str | None = None, X: np.ndarray | None = None, param_index: int = 0, rho: float = 0.6) -> dict[str, Any]:
    sk = df_c["shared_ref_key"].to_numpy() if cov_col is not None else None
    sc = df_c[cov_col].to_numpy() if cov_col is not None else None
    return fit_clustered_meta(df_c[y_col].to_numpy(), df_c[v_col].to_numpy(), df_c["study_id"].to_numpy(), X=X, rho=rho, param_index=param_index, shared_keys=sk, shared_cov=sc)


def run_loso(df_c: pd.DataFrame, y_col: str, v_col: str, cov_col: str) -> dict[str, Any]:
    ests = []
    for st in df_c["study_id"].unique():
        sub = df_c[df_c["study_id"] != st]
        res = fit_c(sub, y_col, v_col, cov_col)
        ests.append((st, str(df_c.loc[df_c["study_id"] == st, "study_label"].iloc[0]), res["est"]))
    df_l = pd.DataFrame(ests, columns=["study_id", "study_label", "est_without"])
    mn, mx = df_l.loc[df_l["est_without"].idxmin()], df_l.loc[df_l["est_without"].idxmax()]
    return {"min_est": float(mn["est_without"]), "min_dropped": str(mn["study_label"]), "max_est": float(mx["est_without"]), "max_dropped": str(mx["study_label"])}


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    p_act, p_ctrl, p_r_emp = load_pelland()
    r_act, r_r_emp = load_robinson()
    p_cv_med = float((p_act["pre.sd"] / p_act["pre.mean"]).median())
    r_cv_med = float((r_act["pre.sd"] / r_act["pre.mean"]).median())

    p_arm = compute_arm_effects(p_act)
    r_arm = compute_arm_effects(r_act)
    p_c, p_dups = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design")
    r_c, r_dups = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design")
    p_ext = build_extreme_contrasts(p_act, "sets.week.fractional", True, "design")
    r_ext = build_extreme_contrasts(r_act, "avg.rir", False, "within.between.design")

    p_c.to_csv(TABLES_DIR / "pelland_contrasts.csv", index=False)
    r_c.to_csv(TABLES_DIR / "robinson_contrasts.csv", index=False)
    p_arm.to_csv(TABLES_DIR / "pelland_arms.csv", index=False)
    r_arm.to_csv(TABLES_DIR / "robinson_arms.csv", index=False)

    summary: dict[str, Any] = {
        "meta": {
            "pelland_r_emp": p_r_emp, "robinson_r_emp": r_r_emp,
            "pelland_cv_pre_median": p_cv_med, "robinson_cv_pre_median": r_cv_med,
            "pelland_cv_by_dim": {k: float((g["pre.sd"] / g["pre.mean"]).median()) for k, g in p_act.groupby("outcome_dim")},
            "robinson_cv_by_dim": {k: float((g["pre.sd"] / g["pre.mean"]).median()) for k, g in r_act.groupby("outcome_dim")},
            "pelland_duplicate_arm_rows": p_dups, "robinson_duplicate_arm_rows": r_dups,
        },
        "primary": {"pelland": {}, "robinson": {}},
        "extreme_arm": {"pelland": {}, "robinson": {}},
        "delta_sd_direct": {},
        "implied_excess_sd_ir_pct": {},
        "dose_origin_regression": {},
        "protocol_sec5_arm_continuous": {},
        "hypotheses": {},
        "mean_variance_regression": {},
        "arm_buckets": {},
        "sensitivity_d_lnCVR": {"pelland": [], "robinson": []},
        "sensitivity_d_lnVR": {"pelland": [], "robinson": []},
    }

    for metric, vcol, ccol in [
        ("lnVR_post", "v_lnVR_post", "cov_ref_lnVR_post"),
        ("lnCVR_post", "v_lnCVR_post", "cov_ref_lnCVR_post"),
        ("d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR"),
        ("d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR"),
        ("d_lnRR", "v_d_lnRR", "cov_ref_d_lnRR"),
    ]:
        summary["primary"]["pelland"][metric] = fit_c(p_c, metric, vcol, ccol)
        summary["primary"]["robinson"][metric] = fit_c(r_c, metric, vcol, ccol)
        summary["extreme_arm"]["pelland"][metric] = fit_c(p_ext, metric, vcol, None)
        summary["extreme_arm"]["robinson"][metric] = fit_c(r_ext, metric, vcol, None)

    # Excess SD_IR strictly on the Delta-lnVR scale
    summary["implied_excess_sd_ir_pct"] = {
        "pelland_overall_d_lnVR_upper": implied_excess_sd_ir_pct(p_cv_med, summary["primary"]["pelland"]["d_lnVR"]["ci_high"]),
        "robinson_overall_d_lnVR_upper": implied_excess_sd_ir_pct(r_cv_med, summary["primary"]["robinson"]["d_lnVR"]["ci_high"]),
        "delta_lnVR_for_2pct_excess_pelland": float(np.log(np.sqrt(p_cv_med ** 2 + 0.02 ** 2) / p_cv_med)),
        "delta_lnVR_for_3pct_excess_pelland": float(np.log(np.sqrt(p_cv_med ** 2 + 0.03 ** 2) / p_cv_med)),
        "delta_lnVR_for_3pct_excess_robinson": float(np.log(np.sqrt(r_cv_med ** 2 + 0.03 ** 2) / r_cv_med)),
    }

    # Direct change-score SD ratio
    summary["delta_sd_direct"]["pelland"] = fit_c(p_c[p_c["lnVR_delta"].notna()], "lnVR_delta", "v_lnVR_delta", "cov_ref_lnVR_post")
    summary["delta_sd_direct"]["robinson"] = fit_c(r_c[r_c["lnVR_delta"].notna()], "lnVR_delta", "v_lnVR_delta", "cov_ref_lnVR_post")

    # Through-the-origin dose-standardized regressions (Delta-dose = 0 -> 0)
    Xp_o = (p_c["abs_delta_dose"].to_numpy() / 10.0)[:, None]
    Xp_log2 = np.log2(p_c["dose_high"].to_numpy() / p_c["dose_low"].to_numpy())[:, None]
    Xr_o = (r_c["abs_delta_dose"].to_numpy() / 3.0)[:, None]
    summary["dose_origin_regression"]["pelland_d_lnVR_per_10sets"] = fit_c(p_c, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR", X=Xp_o, param_index=0)
    summary["dose_origin_regression"]["pelland_d_lnCVR_per_10sets"] = fit_c(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=Xp_o, param_index=0)
    summary["dose_origin_regression"]["pelland_d_lnVR_per_doubling"] = fit_c(p_c, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR", X=Xp_log2, param_index=0)
    summary["dose_origin_regression"]["pelland_d_lnCVR_per_doubling"] = fit_c(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=Xp_log2, param_index=0)
    summary["dose_origin_regression"]["robinson_d_lnVR_per_3rir"] = fit_c(r_c, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR", X=Xr_o, param_index=0)
    summary["dose_origin_regression"]["robinson_d_lnCVR_per_3rir"] = fit_c(r_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=Xr_o, param_index=0)

    # Continuous arm-level regressions adjusted for weeks & train.status
    X_pa = np.column_stack([np.ones(len(p_arm)), p_arm["sets.week.fractional"].to_numpy(dtype=float) / 10.0, p_arm["weeks"].to_numpy(dtype=float) / 10.0, (p_arm["train.status"].str.lower() == "trained").astype(float).to_numpy()])
    X_ra = np.column_stack([np.ones(len(r_arm)), -r_arm["avg.rir"].to_numpy(dtype=float) / 3.0, r_arm["weeks"].to_numpy(dtype=float) / 10.0, (r_arm["train.status"].str.lower() == "trained").astype(float).to_numpy()])
    summary["protocol_sec5_arm_continuous"]["pelland_lnVR_per_10sets"] = fit_clustered_meta(p_arm["lnVR_paired"].to_numpy(), p_arm["v_lnVR_paired"].to_numpy(), p_arm["study_id"].to_numpy(), X=X_pa, param_index=1)
    summary["protocol_sec5_arm_continuous"]["pelland_lnCVR_per_10sets"] = fit_clustered_meta(p_arm["lnCVR_paired"].to_numpy(), p_arm["v_lnCVR_paired"].to_numpy(), p_arm["study_id"].to_numpy(), X=X_pa, param_index=1)
    summary["protocol_sec5_arm_continuous"]["robinson_lnVR_per_3rir"] = fit_clustered_meta(r_arm["lnVR_paired"].to_numpy(), r_arm["v_lnVR_paired"].to_numpy(), r_arm["study_id"].to_numpy(), X=X_ra, param_index=1)
    summary["protocol_sec5_arm_continuous"]["robinson_lnCVR_per_3rir"] = fit_clustered_meta(r_arm["lnCVR_paired"].to_numpy(), r_arm["v_lnCVR_paired"].to_numpy(), r_arm["study_id"].to_numpy(), X=X_ra, param_index=1)

    # H1 (strictly cross_18 vs <=15, logging intermediate count)
    p_cross18 = p_c[(p_c["dose_high"] >= 18) & (p_c["dose_low"] < 18)]
    p_le15 = p_c[p_c["dose_high"] <= 15]
    p_h1_both = p_c[((p_c["dose_high"] >= 18) & (p_c["dose_low"] < 18)) | (p_c["dose_high"] <= 15)]
    summary["meta"]["pelland_h1_intermediate_contrasts"] = int(len(p_c) - len(p_h1_both))
    summary["hypotheses"]["H1_volume_cross_18"] = fit_c(p_cross18, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    summary["hypotheses"]["H1_volume_within_le15"] = fit_c(p_le15, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    X_h1 = np.column_stack([np.ones(len(p_h1_both)), ((p_h1_both["dose_high"] >= 18) & (p_h1_both["dose_low"] < 18)).astype(float).to_numpy()])
    summary["hypotheses"]["H1_cross18_minus_le15"] = fit_c(p_h1_both, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_h1, param_index=1)

    # H2 (direct 0-1 vs 2-5 RIR pairs, avoiding lowest-dose reference exclusion)
    r_fat_direct = build_direct_rir_fatigue_pairs(r_act)
    r_fat_direct.to_csv(TABLES_DIR / "robinson_h2_direct_pairs.csv", index=False)
    summary["hypotheses"]["H2_rir_fatigue_direct_0_1_vs_2_5"] = fit_c(r_fat_direct, "d_lnCVR", "v_d_lnCVR", None)
    summary["hypotheses"]["H2_rir_strict_0_vs_gt0"] = fit_c(r_c[(r_c["dose_high"] == 0.0) & (r_c["dose_low"] > 0.0)], "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    summary["hypotheses"]["H2_rir_stim_le5_vs_gt5"] = fit_c(r_c[(r_c["dose_high"] <= 5.0) & (r_c["dose_low"] > 5.0)], "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")

    # H3 & H4
    summary["hypotheses"]["H3_pelland_ge72h"] = fit_c(p_c[p_c["swelling_safe_72h"]], "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    summary["hypotheses"]["H3_pelland_lt72h_known"] = fit_c(p_c[(~p_c["swelling_safe_72h"]) & (~p_c["swelling_not_reported"])], "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    X_sw = np.column_stack([np.ones(len(p_c)), p_c["swelling_safe_72h"].astype(float).to_numpy()])
    summary["hypotheses"]["H3_pelland_72h_vs_other"] = fit_c(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_sw, param_index=1)

    for ds_name, df_c in [("pelland", p_c), ("robinson", r_c)]:
        summary["hypotheses"][f"H4_{ds_name}_trained"] = fit_c(df_c[df_c["train_status"] == "trained"], "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
        summary["hypotheses"][f"H4_{ds_name}_untrained"] = fit_c(df_c[df_c["train_status"] == "untrained"], "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
        X_tr = np.column_stack([np.ones(len(df_c)), (df_c["train_status"] == "trained").astype(float).to_numpy()])
        summary["hypotheses"][f"H4_{ds_name}_trained_minus_untrained"] = fit_c(df_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_tr, param_index=1)

    # Explicit-dummy FE mean-variance regression
    summary["mean_variance_regression"]["pelland_per_10sets"] = arm_mean_variance_regression(p_act, "sets.week.fractional", 10.0)
    summary["mean_variance_regression"]["robinson_per_3rir"] = arm_mean_variance_regression(r_act, "avg.rir", -3.0)

    # Arm buckets for plots (both lnRR, lnVR, lnCVR)
    for label, mask in [("<=5", p_arm["sets.week.fractional"] <= 5), ("6-15", (p_arm["sets.week.fractional"] > 5) & (p_arm["sets.week.fractional"] <= 15)), ("16-17", (p_arm["sets.week.fractional"] > 15) & (p_arm["sets.week.fractional"] < 18)), (">=18", p_arm["sets.week.fractional"] >= 18)]:
        sub = p_arm[mask]
        summary["arm_buckets"].setdefault("pelland", []).append({
            "bucket": label,
            "lnRR": fit_clustered_meta(sub["lnRR_paired"].to_numpy(), sub["v_lnRR_paired"].to_numpy(), sub["study_id"].to_numpy()),
            "lnVR": fit_clustered_meta(sub["lnVR_paired"].to_numpy(), sub["v_lnVR_paired"].to_numpy(), sub["study_id"].to_numpy()),
            "lnCVR": fit_clustered_meta(sub["lnCVR_paired"].to_numpy(), sub["v_lnCVR_paired"].to_numpy(), sub["study_id"].to_numpy()),
        })
    for label, mask in [("0 RIR", r_arm["avg.rir"] == 0), ("0.1-2 RIR", (r_arm["avg.rir"] > 0) & (r_arm["avg.rir"] <= 2)), ("2.1-5 RIR", (r_arm["avg.rir"] > 2) & (r_arm["avg.rir"] <= 5)), ("5.1-10 RIR", (r_arm["avg.rir"] > 5) & (r_arm["avg.rir"] <= 10)), (">10 RIR", r_arm["avg.rir"] > 10)]:
        sub = r_arm[mask]
        summary["arm_buckets"].setdefault("robinson", []).append({
            "bucket": label,
            "lnRR": fit_clustered_meta(sub["lnRR_paired"].to_numpy(), sub["v_lnRR_paired"].to_numpy(), sub["study_id"].to_numpy()),
            "lnVR": fit_clustered_meta(sub["lnVR_paired"].to_numpy(), sub["v_lnVR_paired"].to_numpy(), sub["study_id"].to_numpy()),
            "lnCVR": fit_clustered_meta(sub["lnCVR_paired"].to_numpy(), sub["v_lnCVR_paired"].to_numpy(), sub["study_id"].to_numpy()),
        })

    # Sensitivity tables for BOTH d_lnCVR and d_lnVR (including n >= 8 and outcome_dim!)
    p_specs = [
        ("Primary (Common-ref, r=emp)", p_c, "cov_ref_"),
        ("Extreme-arm (zero shared arms)", p_ext, None),
        ("Between-subject only", p_c[p_c["design"] == "between"], "cov_ref_"),
        ("Arm n >= 8 only", p_c[(p_c["n_high"] >= 8) & (p_c["n_low"] >= 8)], "cov_ref_"),
        ("Arm n >= 12 only", p_c[(p_c["n_high"] >= 12) & (p_c["n_low"] >= 12)], "cov_ref_"),
        ("Whole-muscle imaging only", p_c[p_c["whole_muscle"]], "cov_ref_"),
        ("1D Muscle thickness only", p_c[p_c["outcome_dim"] == "1D_thickness"], "cov_ref_"),
        ("2D CSA / 3D Volume only", p_c[p_c["outcome_dim"] == "2D_CSA_or_3D_vol"], "cov_ref_"),
        (">=72h post-session only", p_c[p_c["swelling_safe_72h"]], "cov_ref_"),
    ]
    for label, sub, cpref in p_specs:
        summary["sensitivity_d_lnCVR"]["pelland"].append({"spec": label, **fit_c(sub, "d_lnCVR", "v_d_lnCVR", f"{cpref}d_lnCVR" if cpref else None)})
        summary["sensitivity_d_lnVR"]["pelland"].append({"spec": label, **fit_c(sub, "d_lnVR", "v_d_lnVR", f"{cpref}d_lnVR" if cpref else None)})
    for r_val in [0.50, 0.70, 0.85, 0.95]:
        c_r, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design", r_override=r_val)
        summary["sensitivity_d_lnCVR"]["pelland"].append({"spec": f"r = {r_val:.2f}", **fit_c(c_r, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")})
        summary["sensitivity_d_lnVR"]["pelland"].append({"spec": f"r = {r_val:.2f}", **fit_c(c_r, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR")})

    r_specs = [
        ("Primary (Common-ref, r=emp)", r_c, "cov_ref_"),
        ("Extreme-arm (zero shared arms)", r_ext, None),
        ("Between-subject only", r_c[r_c["design"] == "between"], "cov_ref_"),
        ("Arm n >= 8 only", r_c[(r_c["n_high"] >= 8) & (r_c["n_low"] >= 8)], "cov_ref_"),
        ("Arm n >= 12 only", r_c[(r_c["n_high"] >= 12) & (r_c["n_low"] >= 12)], "cov_ref_"),
        ("Whole-muscle imaging only", r_c[r_c["whole_muscle"]], "cov_ref_"),
        ("1D Muscle thickness only", r_c[r_c["outcome_dim"] == "1D_thickness"], "cov_ref_"),
        ("2D CSA / 3D Volume only", r_c[r_c["outcome_dim"] == "2D_CSA_or_3D_vol"], "cov_ref_"),
        ("Set-equated only", r_c[r_c["set_rep_equated"] == "set"], "cov_ref_"),
        ("Rep-equated only", r_c[r_c["set_rep_equated"] == "rep"], "cov_ref_"),
    ]
    for label, sub, cpref in r_specs:
        summary["sensitivity_d_lnCVR"]["robinson"].append({"spec": label, **fit_c(sub, "d_lnCVR", "v_d_lnCVR", f"{cpref}d_lnCVR" if cpref else None)})
        summary["sensitivity_d_lnVR"]["robinson"].append({"spec": label, **fit_c(sub, "d_lnVR", "v_d_lnVR", f"{cpref}d_lnVR" if cpref else None)})
    for r_val in [0.50, 0.70, 0.85, 0.95]:
        c_r, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design", r_override=r_val)
        summary["sensitivity_d_lnCVR"]["robinson"].append({"spec": f"r = {r_val:.2f}", **fit_c(c_r, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")})
        summary["sensitivity_d_lnVR"]["robinson"].append({"spec": f"r = {r_val:.2f}", **fit_c(c_r, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR")})

    summary["loso"] = {
        "pelland_d_lnCVR": run_loso(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR"),
        "robinson_d_lnCVR": run_loso(r_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR"),
    }

    # Programmatic study overlap check on full normalized author string + 4-digit year + fuzzy same-year near-matches
    import difflib
    import re

    def norm_author_year(lbl: str) -> tuple[str, str]:
        s = re.sub(r"[^a-z0-9\s]", " ", str(lbl).lower())
        toks = s.split()
        yr = next((t for t in reversed(toks) if len(t) == 4 and t.isdigit()), "")
        auth = " ".join(t for t in toks if t != yr)
        return (auth, yr)

    p_keys = {norm_author_year(x) for x in p_c["study_label"].unique()}
    r_keys = {norm_author_year(x) for x in r_c["study_label"].unique()}
    overlap = sorted(p_keys & r_keys)
    near_matches = []
    for pa, py in sorted(p_keys):
        for ra, ry in sorted(r_keys):
            if py and py == ry:
                sim = difflib.SequenceMatcher(None, pa, ra).ratio()
                if sim >= 0.70:
                    near_matches.append({"pelland": f"{pa} {py}", "robinson": f"{ra} {ry}", "similarity": round(sim, 3)})
    assert len(overlap) == 0, f"Unexpected exact study overlap: {overlap}"
    assert len(near_matches) == 0, f"Unexpected near-match study overlap: {near_matches}"
    summary["meta"]["study_overlap_count"] = len(overlap)
    summary["meta"]["study_overlap_near_matches"] = near_matches

    inc = pd.concat([
        p_c[["study_id", "study_label"]].drop_duplicates().assign(dataset="pelland_volume"),
        r_c[["study_id", "study_label"]].drop_duplicates().assign(dataset="robinson_rir"),
    ], ignore_index=True)
    inc.to_csv(TABLES_DIR / "included_studies.csv", index=False)

    with open(SUMMARY_JSON, "w") as f:
        json.dump(summary, f, indent=2)

    print("=== ANALYSIS COMPLETE ===")
    print(f"r_emp (post-filter): Pelland={p_r_emp:.3f} (CV_pre={p_cv_med:.3f}), Robinson={r_r_emp:.3f} (CV_pre={r_cv_med:.3f})")
    print("CV_pre by dim — Pelland:", summary["meta"]["pelland_cv_by_dim"], "| Robinson:", summary["meta"]["robinson_cv_by_dim"])
    for ds in ["pelland", "robinson"]:
        print(f"\n--- PRIMARY ({ds.upper()}) ---")
        for m in ["d_lnVR", "d_lnCVR", "d_lnRR"]:
            r = summary["primary"][ds][m]
            print(f"  {m:8s}: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}] (df={r['df_satt']:.1f}, p={r['p_value']:.4f}, tau={r['tau_total']:.3f})")
    print("\n--- THROUGH-THE-ORIGIN DOSE REGRESSION ---")
    for k, r in summary["dose_origin_regression"].items():
        print(f"  {k:30s}: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}] (df={r['df_satt']:.1f}, p={r['p_value']:.4f})")
    print("\n--- EXPLICIT-DUMMY FE MEAN-VARIANCE REGRESSION (CR2) ---")
    for k, mv in summary["mean_variance_regression"].items():
        bm, bd = mv["beta_ln_mean_post"], mv["beta_dose_per_unit"]
        print(f"  {k:20s}: beta_lnMean={bm['est']:+.3f} [{bm['ci_low']:+.3f},{bm['ci_high']:+.3f}] (df={bm['df_satt']:.1f}) | beta_dose={bd['est']:+.4f} [{bd['ci_low']:+.4f},{bd['ci_high']:+.4f}] (df={bd['df_satt']:.1f}, p={bd['p_value']:.4f})")
    print("\n--- FIXED H1 & H2 DIRECT FATIGUE PAIRS ---")
    for k in ["H1_volume_cross_18", "H1_volume_within_le15", "H1_cross18_minus_le15", "H2_rir_fatigue_direct_0_1_vs_2_5"]:
        r = summary["hypotheses"][k]
        print(f"  {k:34s}: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}] (df={r['df_satt']:.1f}, p={r['p_value']:.4f}, J={r['J']}, k={r['k']})")


if __name__ == "__main__":
    main()
