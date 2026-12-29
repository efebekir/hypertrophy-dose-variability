"""Secondary meta-analysis of variation (lnVR / lnCVR) on muscle hypertrophy across two open datasets."""

from __future__ import annotations

import difflib
import json
import re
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
UPO_LAB_STUDY_IDS = {"1", "3", "5", "24"}
ROBINSON_LAB_MAP = {
    "1": "UPO_Gonzalez-Badillo",
    "3": "UPO_Gonzalez-Badillo",
    "5": "UPO_Gonzalez-Badillo",
    "24": "UPO_Gonzalez-Badillo",
    "9": "UFSCar_USP_Libardi",
    "14": "UFSCar_USP_Libardi",
    "15": "UFSCar_USP_Libardi",
    "23": "UFSCar_USP_Libardi",
    "6": "NKUA_Terzis_Zaras",
    "18": "NKUA_Terzis_Zaras",
    "10": "UDC_Iglesias-Soler_Farinas",
    "25": "UDC_Iglesias-Soler_Farinas",
    "2": "NIH_Paulsen_Seynnes",
    "12": "NIH_Paulsen_Seynnes",
}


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
    m = str(measure).strip().lower()
    if (
        any(k in m for k in ["thickness", " mt", "mt ", "(mt)", "circumference"])
        or m == "pectoralis major (b-mode us)"
    ):
        return "1D_thickness"
    if any(k in m for k in ["csa", "cross sectional", "cross-sectional", "volume", "vol"]):
        return "2D_CSA_or_3D_vol"
    raise ValueError(f"Unmapped outcome dimensionality: {measure!r}")


def _filter_valid_delta_and_ri(df: pd.DataFrame, delta_sd: pd.Series) -> tuple[pd.Series, pd.Series, pd.Series]:
    """Filter delta SDs and back-calculated correlations for scale consistency and strict interior bounds.

    Returns (valid_delta_sd, valid_ri, scale_ok_mask).
    """
    pre_m = df["pre.mean"].astype(float)
    post_m = df["post.mean"].astype(float)
    diff_m = post_m - pre_m
    pre_s = df["pre.sd"].astype(float)
    post_s = df["post.sd"].astype(float)

    scale_ok = pd.Series(True, index=df.index)
    if "delta.mean" in df.columns:
        dm = df["delta.mean"].astype(float)
        has_dm = dm.notna()
        sign_conflict = has_dm & (diff_m.abs() > 0.02 * pre_m) & ((dm * diff_m) < 0)
        tol = np.maximum(0.35 * diff_m.abs(), 0.08 * pre_m)
        mag_conflict = has_dm & ((dm - diff_m).abs() > tol)
        scale_ok = ~(sign_conflict | mag_conflict)

    dsd = delta_sd.astype(float)
    ri = (pre_s ** 2 + post_s ** 2 - dsd ** 2) / (2.0 * pre_s * post_s)
    valid_mask = dsd.notna() & (dsd > 0) & scale_ok & (ri > 0.0) & (ri < 0.995)
    return dsd.where(valid_mask), ri.where(valid_mask), scale_ok


def study_balanced_r_emp(df: pd.DataFrame, study_col: str, ri_col: str = "ri_raw") -> float:
    """Median of per-study median pre-post correlations across valid rows."""
    meds = []
    for _, g in df.groupby(study_col):
        vals = g[ri_col].dropna().to_numpy(dtype=float)
        if len(vals) > 0:
            meds.append(float(np.median(vals)))
    return float(np.median(meds)) if meds else float("nan")


def _sym_inv_sqrt(A: np.ndarray, tol: float = 1e-10) -> np.ndarray:
    vals, vecs = np.linalg.eigh(0.5 * (A + A.T))
    inv_sqrt = np.where(vals > tol, 1.0 / np.sqrt(np.maximum(vals, tol)), 0.0)
    return (vecs * inv_sqrt) @ vecs.T


def _cr2_adjustment(V_b: np.ndarray, Xi: np.ndarray, M: np.ndarray) -> np.ndarray:
    """Symmetric Bell-McCaffrey / Pustejovsky-Tipton CR2 matrix matching clubSandwich:::CR2."""
    U_j = np.linalg.cholesky(0.5 * (V_b + V_b.T)).T  # upper-triangular, U_j.T @ U_j == V_b
    P_jj = V_b - Xi @ M @ Xi.T
    return U_j.T @ _sym_inv_sqrt(U_j @ P_jj @ U_j.T) @ U_j


def build_sampling_blocks(
    v: np.ndarray,
    clusters: np.ndarray,
    rho: float = 0.6,
    arm_high_id: np.ndarray | None = None,
    arm_low_id: np.ndarray | None = None,
    measure: np.ndarray | None = None,
    v_hi: np.ndarray | None = None,
    v_lo: np.ndarray | None = None,
    arm_uid: np.ndarray | None = None,
    strict_pd: bool = True,
) -> tuple[list[np.ndarray], list[np.ndarray]]:
    """Build exact arm-decomposed coherent sampling covariance blocks S_j within each cluster.

    - Contrast mode (arm_high_id, arm_low_id, measure, v_hi, v_lo provided):
        c_m = 1.0 if measure[a] == measure[b] else rho
        S[a, b] = c_m * ( +sqrt(v_hi_a*v_hi_b) [ha==hb] + sqrt(v_lo_a*v_lo_b) [la==lb]
                          -sqrt(v_hi_a*v_lo_b) [ha==lb] - sqrt(v_lo_a*v_hi_b) [la==hb] )
      Guaranteed positive-definite for all 0 <= rho < 1 without eigenvalue clamping.
    - Arm-level mode (arm_uid provided):
        S[a, b] = rho * sqrt(v[a] * v[b]) if arm_uid[a] == arm_uid[b] else 0.0
      Zero sampling covariance between independent between-subject arms.
    """
    uniq = np.unique(clusters)
    blocks = [np.where(clusters == c)[0] for c in uniq]
    S_blocks: list[np.ndarray] = []

    use_contrast = (
        arm_high_id is not None and arm_low_id is not None
        and measure is not None and v_hi is not None and v_lo is not None
    )

    for idx in blocks:
        vi = v[idx]
        m = len(idx)
        S = np.zeros((m, m), dtype=float)
        np.fill_diagonal(S, vi)

        if m > 1:
            if use_contrast:
                hi_i = arm_high_id[idx]
                lo_i = arm_low_id[idx]
                ms_i = measure[idx]
                vh_i = v_hi[idx]
                vl_i = v_lo[idx]
                for a in range(m):
                    for b in range(a + 1, m):
                        c_m = 1.0 if ms_i[a] == ms_i[b] else rho
                        cov_ab = 0.0
                        if hi_i[a] == hi_i[b]:
                            cov_ab += float(np.sqrt(vh_i[a] * vh_i[b]))
                        if lo_i[a] == lo_i[b]:
                            cov_ab += float(np.sqrt(vl_i[a] * vl_i[b]))
                        if hi_i[a] == lo_i[b]:
                            cov_ab -= float(np.sqrt(vh_i[a] * vl_i[b]))
                        if lo_i[a] == hi_i[b]:
                            cov_ab -= float(np.sqrt(vl_i[a] * vh_i[b]))
                        val = c_m * cov_ab
                        S[a, b] = val
                        S[b, a] = val
            elif arm_uid is not None:
                au_i = arm_uid[idx]
                sd = np.sqrt(vi)
                for a in range(m):
                    for b in range(a + 1, m):
                        if au_i[a] == au_i[b]:
                            val = float(rho * sd[a] * sd[b])
                            S[a, b] = val
                            S[b, a] = val
            else:
                sd = np.sqrt(vi)
                S = rho * np.outer(sd, sd)
                np.fill_diagonal(S, vi)

        min_eig = float(np.min(np.linalg.eigvalsh(0.5 * (S + S.T))))
        if strict_pd and min_eig <= 0.0:
            raise ValueError(f"Non-PD coherent sampling block (cluster={clusters[idx[0]]}, min_eig={min_eig:.3e}, rho={rho})")
        S_blocks.append(S)
    return blocks, S_blocks


def min_sampling_eigenvalue(
    v: np.ndarray,
    clusters: np.ndarray,
    rho: float = 0.6,
    arm_high_id: np.ndarray | None = None,
    arm_low_id: np.ndarray | None = None,
    measure: np.ndarray | None = None,
    v_hi: np.ndarray | None = None,
    v_lo: np.ndarray | None = None,
) -> float:
    _, S_blocks = build_sampling_blocks(
        v, clusters, rho=rho,
        arm_high_id=arm_high_id, arm_low_id=arm_low_id,
        measure=measure, v_hi=v_hi, v_lo=v_lo, strict_pd=False,
    )
    return float(min(np.min(np.linalg.eigvalsh(0.5 * (S + S.T))) for S in S_blocks))


def fit_clustered_meta(
    y: np.ndarray,
    v: np.ndarray,
    clusters: np.ndarray,
    X: np.ndarray | None = None,
    rho: float = 0.6,
    param_index: int = 0,
    arm_high_id: np.ndarray | None = None,
    arm_low_id: np.ndarray | None = None,
    measure: np.ndarray | None = None,
    v_hi: np.ndarray | None = None,
    v_lo: np.ndarray | None = None,
    arm_uid: np.ndarray | None = None,
) -> dict[str, Any]:
    """CHE-REML meta-analysis with coherent S, symmetric CR2 SEs, and Satterthwaite df."""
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
    if arm_high_id is not None:
        arm_high_id = np.asarray(arm_high_id)[valid]
    if arm_low_id is not None:
        arm_low_id = np.asarray(arm_low_id)[valid]
    if measure is not None:
        measure = np.asarray(measure)[valid]
    if v_hi is not None:
        v_hi = np.asarray(v_hi, dtype=float)[valid]
    if v_lo is not None:
        v_lo = np.asarray(v_lo, dtype=float)[valid]
    if arm_uid is not None:
        arm_uid = np.asarray(arm_uid)[valid]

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

    blocks, S_blocks = build_sampling_blocks(
        v, clusters, rho=rho,
        arm_high_id=arm_high_id, arm_low_id=arm_low_id,
        measure=measure, v_hi=v_hi, v_lo=v_lo, arm_uid=arm_uid,
    )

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
        A_j = _cr2_adjustment(V_b, Xi, M)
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
    is_intercept_only = (p == 1 and bool(np.allclose(X[:, 0], 1.0)))
    if is_intercept_only:
        pi_half = t95 * float(np.sqrt(se ** 2 + tau2_tot))
        pi_low: float | None = est - pi_half
        pi_high: float | None = est + pi_half
    else:
        pi_low, pi_high = None, None

    return {
        "k": int(k), "J": int(J), "df_satt": df_satt,
        "est": est, "se": se, "ci_low": ci_low, "ci_high": ci_high, "p_value": p_val,
        "tau2_study": tau2_s, "tau2_within": tau2_w, "tau_total": float(np.sqrt(tau2_tot)),
        "I2_total": i2_tot, "pi_low": pi_low, "pi_high": pi_high,
        "converged": True,
    }


def fit_3level_clustered_meta(
    y: np.ndarray,
    v: np.ndarray,
    level3_clusters: np.ndarray,
    level2_clusters: np.ndarray,
    arm_high_id: np.ndarray,
    arm_low_id: np.ndarray,
    measure: np.ndarray,
    v_hi: np.ndarray,
    v_lo: np.ndarray,
    rho: float = 0.6,
) -> dict[str, Any]:
    """3-level CHE-REML (~ 1 | lab_id / study_id / obs_id) with S blocked by study_id and CR2 at lab_id."""
    y = np.asarray(y, dtype=float)
    v = np.asarray(v, dtype=float)
    l3 = np.asarray(level3_clusters).astype(str)
    l2 = np.asarray(level2_clusters).astype(str)
    hi = np.asarray(arm_high_id)
    lo = np.asarray(arm_low_id)
    ms = np.asarray(measure)
    vh = np.asarray(v_hi, dtype=float)
    vl = np.asarray(v_lo, dtype=float)

    valid = np.isfinite(y) & np.isfinite(v) & (v > 0)
    y, v, l3, l2, hi, lo, ms, vh, vl = y[valid], v[valid], l3[valid], l2[valid], hi[valid], lo[valid], ms[valid], vh[valid], vl[valid]

    k = len(y)
    J_study = len(np.unique(l2))
    J_lab = len(np.unique(l3))
    X = np.ones((k, 1), dtype=float)

    uniq_l3 = np.unique(l3)
    l3_blocks: list[np.ndarray] = []
    S_l3_blocks: list[np.ndarray] = []
    J_study_l3_blocks: list[np.ndarray] = []

    for lab in uniq_l3:
        idx = np.where(l3 == lab)[0]
        m = len(idx)
        S_lab = np.zeros((m, m), dtype=float)
        J_st = np.zeros((m, m), dtype=float)
        sub_l2 = l2[idx]
        for st in np.unique(sub_l2):
            pos = np.where(sub_l2 == st)[0]
            g_pos = idx[pos]
            _, S_list = build_sampling_blocks(
                v[g_pos], np.zeros(len(g_pos)), rho=rho,
                arm_high_id=hi[g_pos], arm_low_id=lo[g_pos],
                measure=ms[g_pos], v_hi=vh[g_pos], v_lo=vl[g_pos],
            )
            S_lab[np.ix_(pos, pos)] = S_list[0]
            J_st[np.ix_(pos, pos)] = 1.0
        l3_blocks.append(idx)
        S_l3_blocks.append(S_lab)
        J_study_l3_blocks.append(J_st)

    def build_V(t2_lab: float, t2_st: float, t2_w: float) -> list[np.ndarray]:
        return [S_b + t2_lab * np.ones(S_b.shape) + t2_st * J_st + t2_w * np.eye(S_b.shape[0])
                for S_b, J_st in zip(S_l3_blocks, J_study_l3_blocks)]

    def neg_reml(params: np.ndarray) -> float:
        t2_lab = float(np.exp(np.clip(params[0], -23.0, 2.0)))
        t2_st = float(np.exp(np.clip(params[1], -23.0, 2.0)))
        t2_w = float(np.exp(np.clip(params[2], -23.0, 2.0)))
        V_list = build_V(t2_lab, t2_st, t2_w)
        XtWX = 0.0
        XtWy = 0.0
        logdet_V = 0.0
        V_invs = []
        for idx, V_b in zip(l3_blocks, V_list):
            sign, ld = np.linalg.slogdet(V_b)
            if sign <= 0:
                return 1e12
            logdet_V += ld
            V_inv = np.linalg.inv(V_b)
            V_invs.append(V_inv)
            Xi = X[idx]
            XtWX += float((Xi.T @ V_inv @ Xi).item())
            XtWy += float((Xi.T @ V_inv @ y[idx]).item())
        if XtWX <= 0:
            return 1e12
        beta = XtWy / XtWX
        quad = sum(float((y[idx] - beta).T @ V_inv @ (y[idx] - beta)) for idx, V_inv in zip(l3_blocks, V_invs))
        return 0.5 * (logdet_V + np.log(XtWX) + quad)

    best_res = None
    for x0 in [np.array([-10.0, -10.0, -10.0]), np.array([-4.5, -5.0, -4.5]), np.array([-8.0, -4.5, -5.0])]:
        res = optimize.minimize(neg_reml, x0=x0, method="L-BFGS-B", bounds=[(-23.0, 2.0)] * 3)
        if res.success and (best_res is None or res.fun < best_res.fun):
            best_res = res
    if best_res is None or not best_res.success:
        best_res = optimize.minimize(neg_reml, x0=np.array([-6.0, -6.0, -6.0]), method="Powell", bounds=[(-23.0, 2.0)] * 3)

    t2_lab = 0.0 if np.exp(best_res.x[0]) < 1e-8 else float(np.exp(best_res.x[0]))
    t2_st = 0.0 if np.exp(best_res.x[1]) < 1e-8 else float(np.exp(best_res.x[1]))
    t2_w = 0.0 if np.exp(best_res.x[2]) < 1e-8 else float(np.exp(best_res.x[2]))

    V_list = build_V(t2_lab, t2_st, t2_w)
    XtWX = 0.0
    XtWy = 0.0
    V_invs = []
    for idx, V_b in zip(l3_blocks, V_list):
        V_inv = np.linalg.inv(V_b)
        V_invs.append(V_inv)
        XtWX += float((X[idx].T @ V_inv @ X[idx]).item())
        XtWy += float((X[idx].T @ V_inv @ y[idx]).item())

    M = np.array([[1.0 / XtWX]])
    beta = np.array([XtWy / XtWX])
    cM = M[0:1, :]

    meat = 0.0
    LX_list: list[np.ndarray] = []
    LVL_diag = np.zeros(J_lab)
    for j, (idx, V_b, W_b) in enumerate(zip(l3_blocks, V_list, V_invs)):
        Xi = X[idx]
        ei = y[idx] - Xi @ beta
        A_j = _cr2_adjustment(V_b, Xi, M)
        u_j = float((Xi.T @ W_b @ (A_j @ ei)).item())
        meat += u_j * u_j
        L_j = cM @ Xi.T @ W_b @ A_j
        LX_list.append(L_j @ Xi)
        LVL_diag[j] = float((L_j @ V_b @ L_j.T).item())

    cov_cr2 = float(M[0, 0] * meat * M[0, 0])
    est = float(beta[0])
    se = float(np.sqrt(max(cov_cr2, 1e-16)))
    LX_mat = np.vstack(LX_list)
    G = np.diag(LVL_diag) - (LX_mat @ M @ LX_mat.T)
    df_satt = float(max((float(np.trace(G)) ** 2) / max(float(np.sum(G * G)), 1e-16), 1.0))

    t95 = float(stats.t.ppf(0.975, df=df_satt))
    p_val = float(2.0 * (1.0 - stats.t.cdf(abs(est / se), df=df_satt)))
    tau2_tot = t2_lab + t2_st + t2_w

    return {
        "k": int(k), "J_study": int(J_study), "J_lab": int(J_lab),
        "df_satt": df_satt, "est": est, "se": se,
        "ci_low": est - t95 * se, "ci_high": est + t95 * se,
        "p_value": p_val,
        "tau2_lab": t2_lab, "tau2_study": t2_st, "tau2_within": t2_w,
        "tau_total": float(np.sqrt(tau2_tot)),
        "converged": bool(best_res.success),
    }


def assign_pelland_strata_and_pairing(df: pd.DataFrame) -> pd.DataFrame:
    """Assign audited canonical study_id, stratum_id, arm_uid, and verified contralateral pairing flag."""
    out = df.copy()
    raw_sid = out["number"].astype(str)
    out["raw_study_id"] = raw_sid

    # Merge Longo 2022 (raw IDs 2 and 3) into a single study cluster (1 paper, 28 participants, 2 rest cohorts)
    out["study_id"] = np.where(raw_sid.isin(["2", "3"]), "2_3", raw_sid)

    stratum = []
    pair_note = []
    for _, row in out.iterrows():
        rs = str(row["raw_study_id"])
        if rs == "2":
            stratum.append("rest3_LI")
            pair_note.append("Longo 2022 single 28-participant 4-protocol split-leg paper (3.0 min rest cohort; merged with ID 3; design=mixed, contralateral within stratum)")
        elif rs == "3":
            stratum.append("rest1.5_SI")
            pair_note.append("Longo 2022 single 28-participant 4-protocol split-leg paper (1.5 min rest cohort; merged with ID 2; design=mixed, contralateral within stratum)")
        else:
            stratum.append("all")
            if rs == "9":
                pair_note.append("Volume-equated split (2x/wk) vs full-body (4x/wk); differs by 4 indirect triceps sets")
            elif rs == "38":
                pair_note.append("3-arm mixed unilateral/between (19 men); r_limb=0 applied conservatively")
            elif rs == "51":
                pair_note.append("Mixed unilateral/between design; r_limb=0 applied conservatively")
            elif rs == "67":
                pair_note.append("Tagged within-unilateral but unequal sex counts (6M/5F vs 5M/5F); r_limb=0 applied")
            else:
                pair_note.append("")
    out.loc[out["study_id"] == "2_3", "design"] = "mixed"
    out["stratum_id"] = stratum
    out["audit_note"] = pair_note
    # Include stratum_id in arm_uid so Longo 2022 group IDs 1/2 in cohorts A and B stay distinct
    out["arm_uid"] = out["study_id"].astype(str) + "||" + out["stratum_id"].astype(str) + "||" + out["group"].astype(str)
    # Verified contralateral pairs (equal n, within stratum): Longo 2022 (2_3), Sooneste 2013 (45), Hammarström 2020 (65)
    out["is_paired_study"] = out["study_id"].isin(["2_3", "45", "65"])
    out["lab_id"] = "pelland_" + out["study_id"].astype(str)
    return out


def assign_robinson_strata_and_pairing(df: pd.DataFrame) -> pd.DataFrame:
    """Assign audited canonical study_id, stratum_id, arm_uid, lab_id, and verified contralateral pairing flag."""
    out = df.copy()
    sid = out["study"].astype(str)
    out["raw_study_id"] = sid
    out["study_id"] = sid

    stratum = []
    notes = []
    for _, row in out.iterrows():
        s = str(row["study_id"])
        gname = str(row["group.name"]).strip()
        load = float(row["load.set"]) if pd.notna(row["load.set"]) else np.nan
        if s == "9":  # Lasevicius 2019: 2x2 load (80% vs 30%) x failure unilateral
            st_lbl = "80pct" if (np.isfinite(load) and load >= 50) else "30pct"
            stratum.append(st_lbl)
            notes.append("2x2 load x failure unilateral; stratified by load")
        elif s == "14":  # Nobrega 2017: 2x2 load (80% vs 30%) x failure unilateral
            st_lbl = "80pct" if (np.isfinite(load) and load >= 50) else "30pct"
            stratum.append(st_lbl)
            notes.append("2x2 load x failure unilateral; stratified by load (30% arms coded avg.rir=0.0 upstream)")
        elif s == "17":  # Rissanen 2022: 2x2 sex x velocity-loss between-subject
            sex = float(row["sex.percent.male"])
            st_lbl = "male" if sex >= 50 else "female"
            stratum.append(st_lbl)
            notes.append("2x2 sex x velocity-loss; stratified by sex")
        else:
            stratum.append("all")
            if s in UPO_LAB_STUDY_IDS:
                notes.append("UPO velocity-loss lab (set-equated; higher-VL arms perform 1.7x-10.2x more reps/set; bar-graph digitization)")
            elif s == "22":
                notes.append("Contains n=3 arm (10 RPE)")
            else:
                notes.append("")
    out["stratum_id"] = stratum
    out["audit_note"] = notes
    out["arm_uid"] = out["study_id"].astype(str) + "||" + out["stratum_id"].astype(str) + "||" + out["group"].astype(str)
    # Verified contralateral-limb pairs: Lasevicius (9, within load stratum), Andersen (12),
    # Nobrega (14, within load stratum), Santanielo (15), Lacerda (21)
    out["is_paired_study"] = out["study_id"].isin(["9", "12", "14", "15", "21"])
    out["lab_id"] = [ROBINSON_LAB_MAP.get(str(s), f"robinson_{s}") for s in out["study_id"]]
    return out


def _compute_dim_r_map(df: pd.DataFrame, r_overall: float) -> tuple[dict[str, float], dict[str, int]]:
    r_map: dict[str, float] = {}
    n_map: dict[str, int] = {}
    for dim, g in df.groupby("outcome_dim"):
        n_val = int(g["ri_raw"].notna().sum())
        n_map[str(dim)] = n_val
        if n_val >= 3:
            r_map[str(dim)] = weighted_median(g["ri_raw"].to_numpy(dtype=float), g["n"].to_numpy(dtype=float))
        else:
            r_map[str(dim)] = r_overall
    return r_map, n_map


def load_pelland() -> tuple[pd.DataFrame, pd.DataFrame, float, dict[str, float], dict[str, int]]:
    df = pd.read_excel(PELLAND_XLSX, sheet_name="Data")
    hyp = df[df["outcome"] == "Hypertrophy"].copy()

    hyp["pre.sd"] = hyp["pre.sd"].where(hyp["pre.sd"].notna(), hyp["pre.se"] * np.sqrt(hyp["n"]))
    hyp["post.sd"] = hyp["post.sd"].where(hyp["post.sd"].notna(), hyp["post.se"] * np.sqrt(hyp["n"]))

    complete = (
        (hyp["n"] > 2) & (hyp["pre.mean"] > 0) & (hyp["post.mean"] > 0)
        & (hyp["pre.sd"] > 0) & (hyp["post.sd"] > 0)
    )
    hyp = hyp[complete].copy()

    designs = set(hyp["design"].astype(str).str.strip().str.lower().unique())
    assert designs.issubset(VALID_DESIGNS), f"Unexpected design labels in Pelland: {designs}"

    hrs = hyp["hypertrophy.measure.hours"].astype(str).str.strip()
    hyp["swelling_safe_72h"] = hrs.isin(SWEL_72H_VALUES)
    hyp["swelling_not_reported"] = hrs.str.lower().isin(["not reported", "nan", "none", ""])
    hyp["whole_muscle"] = hyp["hyp.whole.or.fiber"].astype(str).str.strip().str.lower() == "whole"
    hyp["outcome_dim"] = [classify_outcome_dim(m, w) for m, w in zip(hyp["measure"], hyp["whole_muscle"])]
    hyp["study_label"] = hyp["first.author"].astype(str).str.strip() + " " + hyp["year"].astype(str)
    hyp["delta_sd_rec"] = hyp["delta.sd"].copy()

    # Split active arms vs non-training controls BEFORE computing empirical r_emp
    controls = hyp[hyp["sets.week.fractional"] == 0].copy()
    active = hyp[hyp["sets.week.fractional"] > 0].copy()

    # Track direct delta.sd-only r_emp for transparency alongside delta.sd -> delta.se -> delta.ci -> delta.t.value
    dsd_only_valid, ri_dsd_only, _ = _filter_valid_delta_and_ri(active, active["delta.sd"])
    active["delta_sd_rec"] = dsd_only_valid
    active["ri_dsd_only"] = ri_dsd_only

    delta_se = active["delta.se"].copy()
    if "delta.ci.upper" in active.columns and "delta.ci.lower" in active.columns:
        t_crit_ci = 2.0 * stats.t.ppf(0.975, df=active["n"] - 1)
        delta_se = delta_se.where(delta_se.notna(), (active["delta.ci.upper"] - active["delta.ci.lower"]) / t_crit_ci)
    num = active["delta.mean"].where(active["delta.mean"].notna(), active["post.mean"] - active["pre.mean"])
    delta_se = delta_se.where(delta_se.notna(), np.abs(num / active["delta.t.value"]))
    delta_sd_for_r = active["delta.sd"].where(active["delta.sd"].notna(), delta_se * np.sqrt(active["n"]))

    _, ri, _ = _filter_valid_delta_and_ri(active, delta_sd_for_r)
    active["ri_raw"] = ri
    r_emp = weighted_median(ri.to_numpy(dtype=float), active["n"].to_numpy(dtype=float))
    r_dim_map, r_dim_n = _compute_dim_r_map(active, r_emp)
    active["ri_emp"] = r_emp
    active["ri_dim"] = active["outcome_dim"].map(r_dim_map).astype(float)
    active["ri_row_wins"] = active["ri_raw"].clip(0.0, 0.95).fillna(active["ri_dim"])

    active = assign_pelland_strata_and_pairing(active)
    return active, controls, r_emp, r_dim_map, r_dim_n


def load_robinson() -> tuple[pd.DataFrame, float, dict[str, float], dict[str, int]]:
    df = pd.read_excel(ROBINSON_XLSX, sheet_name="Dataset")
    hyp = df[df["outcome"] == "Hypertrophy"].copy()

    hyp["pre.sd"] = hyp["pre.sd"].where(hyp["pre.sd"].notna(), hyp["pre.se"] * np.sqrt(hyp["n"]))
    hyp["post.sd"] = hyp["post.sd"].where(hyp["post.sd"].notna(), hyp["post.se"] * np.sqrt(hyp["n"]))

    complete = (
        (hyp["n"] > 2) & (hyp["pre.mean"] > 0) & (hyp["post.mean"] > 0)
        & (hyp["pre.sd"] > 0) & (hyp["post.sd"] > 0)
    )
    hyp = hyp[complete].copy()

    designs = set(hyp["within.between.design"].astype(str).str.strip().str.lower().unique())
    assert designs.issubset(VALID_DESIGNS), f"Unexpected design labels in Robinson: {designs}"

    m_low = hyp["measure"].astype(str).str.lower()
    hyp["whole_muscle"] = ~(m_low.str.contains("biopsy") | m_low.str.contains("biospy") | m_low.str.contains("fiber"))
    hyp["outcome_dim"] = [classify_outcome_dim(m, w) for m, w in zip(hyp["measure"], hyp["whole_muscle"])]
    hyp["study_label"] = hyp["author.year"].astype(str).str.strip()

    # Back-calculate row-level pre-post correlation strictly from filtered reported delta.sd in Robinson
    valid_dsd, ri, _ = _filter_valid_delta_and_ri(hyp, hyp["delta.sd"])
    hyp["delta_sd_rec"] = valid_dsd
    hyp["ri_raw"] = ri
    r_emp = weighted_median(ri.to_numpy(dtype=float), hyp["n"].to_numpy(dtype=float))
    r_dim_map, r_dim_n = _compute_dim_r_map(hyp, r_emp)
    hyp["ri_emp"] = r_emp
    hyp["ri_dim"] = hyp["outcome_dim"].map(r_dim_map).astype(float)
    hyp["ri_row_wins"] = hyp["ri_raw"].clip(0.0, 0.95).fillna(hyp["ri_dim"])

    hyp = assign_robinson_strata_and_pairing(hyp)
    return hyp, r_emp, r_dim_map, r_dim_n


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
    st: str, meas: str, stratum_id: str, hi: dict, lo: dict, dose_col: str, design_col: str,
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
    # Apply r_limb rescaling strictly to verified contralateral-limb arm pairs
    is_paired_limbs = bool(hi.get("is_paired_study", False) and lo.get("is_paired_study", False) and hi["stratum_id"] == lo["stratum_id"] and n1 == n2)
    rl_eff = r_limb if (is_paired_limbs and r_limb > 0) else 0.0
    sd_mult = 1.0 - rl_eff ** 2

    def _split_paired_var(v1: float, v2: float, cross_cov: float) -> tuple[float, float, float]:
        tot = max(v1 + v2 - 2.0 * cross_cov, 1e-16)
        w1 = v1 / max(v1 + v2, 1e-16)
        return tot * w1, tot * (1.0 - w1), tot

    bc = 1.0 / (2.0 * (n1 - 1.0)) - 1.0 / (2.0 * (n2 - 1.0))

    lnVR_post = np.log(s1_post / s2_post) + bc
    v_hi_lnVR_post = sd_mult * (1.0 / (2.0 * (n1 - 1.0)))
    v_lo_lnVR_post = sd_mult * (1.0 / (2.0 * (n2 - 1.0)))
    v_lnVR_post = v_hi_lnVR_post + v_lo_lnVR_post

    # Exact cross-limb covariance for mean term: -2 * r_limb * CV1 * CV2 / sqrt(n1 * n2)
    m_hi_post, m_lo_post, _ = _split_paired_var(
        cv1_post ** 2 / n1, cv2_post ** 2 / n2,
        rl_eff * cv1_post * cv2_post / np.sqrt(n1 * n2),
    )
    lnCVR_post = np.log(cv1_post / cv2_post) + bc
    v_hi_lnCVR_post = m_hi_post + v_hi_lnVR_post
    v_lo_lnCVR_post = m_lo_post + v_lo_lnVR_post
    v_lnCVR_post = v_hi_lnCVR_post + v_lo_lnCVR_post

    lnVR_pre = np.log(s1_pre / s2_pre) + bc
    v_hi_lnVR_pre = v_hi_lnVR_post
    v_lo_lnVR_pre = v_lo_lnVR_post
    v_lnVR_pre = v_lnVR_post

    m_hi_pre, m_lo_pre, _ = _split_paired_var(
        cv1_pre ** 2 / n1, cv2_pre ** 2 / n2,
        rl_eff * cv1_pre * cv2_pre / np.sqrt(n1 * n2),
    )
    lnCVR_pre = np.log(cv1_pre / cv2_pre) + bc
    v_hi_lnCVR_pre = m_hi_pre + v_hi_lnVR_pre
    v_lo_lnCVR_pre = m_lo_pre + v_lo_lnVR_pre
    v_lnCVR_pre = v_hi_lnCVR_pre + v_lo_lnCVR_pre

    d_lnVR = lnVR_post - lnVR_pre
    v_hi_d_lnVR = sd_mult * ((1.0 - r1 ** 2) / (n1 - 1.0))
    v_lo_d_lnVR = sd_mult * ((1.0 - r2 ** 2) / (n2 - 1.0))
    v_d_lnVR = v_hi_d_lnVR + v_lo_d_lnVR

    v_rr1 = (cv1_pre ** 2 + cv1_post ** 2 - 2.0 * r1 * cv1_pre * cv1_post) / n1
    v_rr2 = (cv2_pre ** 2 + cv2_post ** 2 - 2.0 * r2 * cv2_pre * cv2_post) / n2
    d_lnRR = np.log(m1_post / m1_pre) - np.log(m2_post / m2_pre)
    v_hi_d_lnRR, v_lo_d_lnRR, v_d_lnRR = _split_paired_var(v_rr1, v_rr2, rl_eff * np.sqrt(v_rr1 * v_rr2))

    d_lnCVR = lnCVR_post - lnCVR_pre
    v_hi_d_lnCVR = v_hi_d_lnRR + v_hi_d_lnVR
    v_lo_d_lnCVR = v_lo_d_lnRR + v_lo_d_lnVR
    v_d_lnCVR = v_hi_d_lnCVR + v_lo_d_lnCVR

    dsd1 = float(hi.get("delta_sd_rec", np.nan))
    dsd2 = float(lo.get("delta_sd_rec", np.nan))
    if np.isfinite(dsd1) and np.isfinite(dsd2) and dsd1 > 0 and dsd2 > 0:
        lnVR_delta = np.log(dsd1 / dsd2) + bc
        v_hi_lnVR_delta = v_hi_lnVR_post
        v_lo_lnVR_delta = v_lo_lnVR_post
        v_lnVR_delta = v_lnVR_post
    else:
        lnVR_delta = float("nan")
        v_hi_lnVR_delta = float("nan")
        v_lo_lnVR_delta = float("nan")
        v_lnVR_delta = float("nan")

    return {
        "study_id": str(st),
        "raw_study_id": str(hi.get("raw_study_id", st)),
        "lab_id": str(hi.get("lab_id", st)),
        "study_label": str(hi["study_label"]),
        "measure": str(meas),
        "stratum_id": str(stratum_id),
        "arm_high_id": str(hi["arm_uid"]),
        "arm_low_id": str(lo["arm_uid"]),
        "outcome_dim": str(hi["outcome_dim"]),
        "shared_ref_key": f"{st}||{meas}||{stratum_id}||{lo['group']}",
        "design": design_str,
        "is_paired_limbs": is_paired_limbs,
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
        "lnVR_post": lnVR_post, "v_lnVR_post": v_lnVR_post, "v_hi_lnVR_post": v_hi_lnVR_post, "v_lo_lnVR_post": v_lo_lnVR_post,
        "lnCVR_post": lnCVR_post, "v_lnCVR_post": v_lnCVR_post, "v_hi_lnCVR_post": v_hi_lnCVR_post, "v_lo_lnCVR_post": v_lo_lnCVR_post,
        "lnVR_pre": lnVR_pre, "v_lnVR_pre": v_lnVR_pre, "v_hi_lnVR_pre": v_hi_lnVR_pre, "v_lo_lnVR_pre": v_lo_lnVR_pre,
        "lnCVR_pre": lnCVR_pre, "v_lnCVR_pre": v_lnCVR_pre, "v_hi_lnCVR_pre": v_hi_lnCVR_pre, "v_lo_lnCVR_pre": v_lo_lnCVR_pre,
        "d_lnVR": d_lnVR, "v_d_lnVR": v_d_lnVR, "v_hi_d_lnVR": v_hi_d_lnVR, "v_lo_d_lnVR": v_lo_d_lnVR,
        "d_lnCVR": d_lnCVR, "v_d_lnCVR": v_d_lnCVR, "v_hi_d_lnCVR": v_hi_d_lnCVR, "v_lo_d_lnCVR": v_lo_d_lnCVR,
        "d_lnRR": d_lnRR, "v_d_lnRR": v_d_lnRR, "v_hi_d_lnRR": v_hi_d_lnRR, "v_lo_d_lnRR": v_lo_d_lnRR,
        "lnVR_delta": lnVR_delta, "v_lnVR_delta": v_lnVR_delta, "v_hi_lnVR_delta": v_hi_lnVR_delta, "v_lo_lnVR_delta": v_lo_lnVR_delta,
    }


def build_common_ref_contrasts(
    df: pd.DataFrame, dose_col: str, higher_is_more_dose: bool, design_col: str,
    r_col: str = "ri_emp", r_override: float | None = None, r_limb: float = 0.0,
) -> tuple[pd.DataFrame, int]:
    dup_count = int(df.duplicated(subset=["study_id", "measure", "stratum_id", "group"]).sum())
    rows = []
    for (st, meas, strat), g in df.groupby(["study_id", "measure", "stratum_id"], sort=False):
        g_arms = g.drop_duplicates(subset=["group"]).copy()
        if g_arms[dose_col].nunique() < 2:
            continue
        g_arms["_n_neg"] = -g_arms["n"].astype(float)
        asc = True if higher_is_more_dose else False
        g_sorted = g_arms.sort_values([dose_col, "_n_neg", "group"], ascending=[asc, True, True])
        ref = g_sorted.iloc[0].drop("_n_neg").to_dict()
        hi_top = g_sorted.iloc[-1].drop("_n_neg").to_dict()
        ref_dose = float(ref[dose_col])
        for _, arm_s in g_sorted.iloc[1:].iterrows():
            arm = arm_s.drop("_n_neg").to_dict()
            if float(arm[dose_col]) == ref_dose:
                # Retain tied lowest-dose arms by pairing against highest-dose arm (spanning tree; coherent S handles shared hi)
                rows.append(_contrast_row(st, meas, strat, hi_top, arm, dose_col, design_col, r_col=r_col, r_override=r_override, r_limb=r_limb))
            else:
                rows.append(_contrast_row(st, meas, strat, arm, ref, dose_col, design_col, r_col=r_col, r_override=r_override, r_limb=r_limb))
    return pd.DataFrame(rows), dup_count


def build_extreme_contrasts(
    df: pd.DataFrame, dose_col: str, higher_is_more_dose: bool, design_col: str,
    r_col: str = "ri_emp", r_override: float | None = None, r_limb: float = 0.0,
) -> pd.DataFrame:
    rows = []
    for (st, meas, strat), g in df.groupby(["study_id", "measure", "stratum_id"], sort=False):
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
        rows.append(_contrast_row(st, meas, strat, hi, lo, dose_col, design_col, r_col=r_col, r_override=r_override, r_limb=r_limb))
    return pd.DataFrame(rows)


def build_direct_rir_fatigue_pairs(
    df: pd.DataFrame,
    hi_max: float = 1.0,
    lo_min: float = 2.0,
    lo_max: float = 5.0,
    lo_strict_gt: bool = False,
) -> pd.DataFrame:
    """Non-redundant spanning-tree direct near-failure vs moderate-RIR pairs within each stratum."""
    rows = []
    for (st, meas, strat), g in df.groupby(["study_id", "measure", "stratum_id"], sort=False):
        g_arms = g.drop_duplicates(subset=["group"]).to_dict("records")
        hi_arms = sorted(
            [a for a in g_arms if float(a["avg.rir"]) <= hi_max],
            key=lambda a: (float(a["avg.rir"]), -float(a["n"]), str(a["group"])),
        )
        lo_arms = sorted(
            [
                a for a in g_arms
                if ((float(a["avg.rir"]) > lo_min) if lo_strict_gt else (float(a["avg.rir"]) >= lo_min))
                and float(a["avg.rir"]) <= lo_max
            ],
            key=lambda a: (-float(a["avg.rir"]), -float(a["n"]), str(a["group"])),
        )
        if not hi_arms or not lo_arms:
            continue
        # Spanning tree: a + b - 1 linearly independent pairs (avoids K_{2,2} rank degeneracy)
        hi_ref, lo_ref = hi_arms[0], lo_arms[0]
        for lo in lo_arms:
            rows.append(_contrast_row(st, meas, strat, hi_ref, lo, "avg.rir", "within.between.design"))
        for hi in hi_arms[1:]:
            rows.append(_contrast_row(st, meas, strat, hi, lo_ref, "avg.rir", "within.between.design"))
    return pd.DataFrame(rows)


def arm_mean_variance_regression(df: pd.DataFrame, dose_col: str, dose_scale: float) -> dict[str, Any]:
    """Explicit-dummy study-measure-stratum FE WLS of bias-corrected ln(s_post) with symmetric CR2."""
    d = df.copy()
    d["cluster_sm"] = d["study_id"].astype(str) + "||" + d["measure"].astype(str) + "||" + d["stratum_id"].astype(str)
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
            A_j = _cr2_adjustment(V_b, Xi, M)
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
        "k_arms": int(len(d)), "J_studies": int(J), "n_params": int(p),
        "n_clusters_sm": int(d["cluster_sm"].nunique()),
        "beta_ln_mean_post": cr2_param(0),
        "beta_ln_sd_pre": cr2_param(1),
        "beta_dose_per_unit": cr2_param(3),
        "dose_scale": dose_scale,
    }


def fit_c(
    df_c: pd.DataFrame,
    y_col: str,
    metric: str | None = None,
    X: np.ndarray | None = None,
    param_index: int = 0,
    rho: float = 0.6,
) -> dict[str, Any]:
    """Fit CHE-REML+CR2 on a contrast DataFrame using exact arm-decomposed coherent S."""
    m = metric if metric is not None else y_col
    return fit_clustered_meta(
        df_c[y_col].to_numpy(dtype=float),
        df_c[f"v_{m}"].to_numpy(dtype=float),
        df_c["study_id"].to_numpy(),
        X=X, rho=rho, param_index=param_index,
        arm_high_id=df_c["arm_high_id"].to_numpy(),
        arm_low_id=df_c["arm_low_id"].to_numpy(),
        measure=df_c["measure"].to_numpy(),
        v_hi=df_c[f"v_hi_{m}"].to_numpy(dtype=float),
        v_lo=df_c[f"v_lo_{m}"].to_numpy(dtype=float),
    )


def fit_ancova(
    df_c: pd.DataFrame,
    post_col: str,
    pre_col: str,
    r_val: float,
    rho: float = 0.6,
) -> dict[str, Any]:
    """Conditional CHE-REML+CR2 ANCOVA: post_ratio ~ 1 + pre_ratio with V_cond = (1 - r^4) * S_post."""
    d_cond = df_c.copy()
    scale = max(1.0 - float(r_val) ** 4, 1e-6)
    for col in [f"v_{post_col}", f"v_hi_{post_col}", f"v_lo_{post_col}"]:
        d_cond[col] = d_cond[col].to_numpy(dtype=float) * scale

    X = np.column_stack([np.ones(len(d_cond)), d_cond[pre_col].to_numpy(dtype=float)])
    icpt = fit_c(d_cond, post_col, metric=post_col, X=X, param_index=0, rho=rho)
    slope = fit_c(d_cond, post_col, metric=post_col, X=X, param_index=1, rho=rho)
    cor_raw = float(np.corrcoef(d_cond[pre_col].to_numpy(dtype=float), d_cond[post_col].to_numpy(dtype=float))[0, 1])
    res: dict[str, Any] = {
        "r_used": float(r_val),
        "cond_scale_1_minus_r4": scale,
        "intercept": icpt,
        "beta_pre": slope,
        "raw_cor_pre_post": cor_raw,
    }
    if post_col == "lnVR_post":
        res["implied_r_eff"] = float(np.sqrt(max(slope["est"], 0.0))) if np.isfinite(slope["est"]) else float("nan")
    return res


def fit_arm_meta(
    df_a: pd.DataFrame,
    y_col: str,
    v_col: str,
    X: np.ndarray | None = None,
    param_index: int = 0,
    rho: float = 0.6,
) -> dict[str, Any]:
    """Arm-level CHE-REML+CR2 with sampling covariance blocked strictly by arm_uid."""
    return fit_clustered_meta(
        df_a[y_col].to_numpy(dtype=float),
        df_a[v_col].to_numpy(dtype=float),
        df_a["study_id"].to_numpy(),
        X=X, rho=rho, param_index=param_index,
        arm_uid=df_a["arm_uid"].to_numpy(),
    )


def run_loso(df_c: pd.DataFrame, metric: str) -> dict[str, Any]:
    ests = []
    for st in df_c["study_id"].unique():
        sub = df_c[df_c["study_id"] != st]
        res = fit_c(sub, metric)
        ests.append((st, str(df_c.loc[df_c["study_id"] == st, "study_label"].iloc[0]), res["est"], res["p_value"]))
    df_l = pd.DataFrame(ests, columns=["study_id", "study_label", "est_without", "p_without"])
    mn = df_l.loc[df_l["est_without"].idxmin()]
    mx = df_l.loc[df_l["est_without"].idxmax()]
    return {
        "min_est": float(mn["est_without"]), "min_dropped": str(mn["study_label"]), "min_p": float(mn["p_without"]),
        "max_est": float(mx["est_without"]), "max_dropped": str(mx["study_label"]), "max_p": float(mx["p_without"]),
    }


def build_table_s1(p_act: pd.DataFrame, r_act: pd.DataFrame, p_c: pd.DataFrame, r_c: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for ds_name, act_df, c_df, dose_unit in [
        ("pelland_volume", p_act, p_c, "sets/wk"),
        ("robinson_rir", r_act, r_c, "avg RIR"),
    ]:
        for sid, gc in c_df.groupby("study_id", sort=False):
            ga = act_df[act_df["study_id"].astype(str) == str(sid)]
            notes = "; ".join(sorted({n for n in ga["audit_note"].astype(str).unique() if n}))
            measures = "; ".join(sorted(gc["measure"].astype(str).unique()))
            dims = "; ".join(sorted(gc["outcome_dim"].astype(str).unique()))
            strata = "; ".join(sorted(gc["stratum_id"].astype(str).unique()))
            d_min = float(min(gc["dose_low"].min(), gc["dose_high"].min()))
            d_max = float(max(gc["dose_low"].max(), gc["dose_high"].max()))
            sw72 = bool(gc["swelling_safe_72h"].all()) if ds_name == "pelland_volume" else ""
            sreq = "; ".join(sorted({x for x in gc["set_rep_equated"].astype(str).unique() if x})) if ds_name == "robinson_rir" else ""
            rows.append({
                "dataset": ds_name,
                "study_id": str(sid),
                "study_label": str(gc["study_label"].iloc[0]),
                "lab_id": str(gc["lab_id"].iloc[0]),
                "design": str(gc["design"].iloc[0]),
                "is_paired_limbs": bool(gc["is_paired_limbs"].any()),
                "strata": strata,
                "train_status": str(gc["train_status"].iloc[0]),
                "weeks": float(gc["weeks"].iloc[0]),
                "n_min": int(min(gc["n_high"].min(), gc["n_low"].min())),
                "n_max": int(max(gc["n_high"].max(), gc["n_low"].max())),
                "k_contrasts": int(len(gc)),
                "dose_unit": dose_unit,
                "dose_min": round(d_min, 2),
                "dose_max": round(d_max, 2),
                "outcome_dim": dims,
                "measures": measures,
                "set_rep_equated": sreq,
                "swelling_safe_72h": sw72,
                "audit_notes": notes,
            })
    return pd.DataFrame(rows)


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    p_act, p_ctrl, p_r_emp, p_r_dim_map, p_r_dim_n = load_pelland()
    r_act, r_r_emp, r_r_dim_map, r_r_dim_n = load_robinson()
    p_cv_med_all = float((p_act["pre.sd"] / p_act["pre.mean"]).median())
    r_cv_med_all = float((r_act["pre.sd"] / r_act["pre.mean"]).median())
    p_cv_by_dim_all = {k: float((g["pre.sd"] / g["pre.mean"]).median()) for k, g in p_act.groupby("outcome_dim")}
    r_cv_by_dim_all = {k: float((g["pre.sd"] / g["pre.mean"]).median()) for k, g in r_act.groupby("outcome_dim")}

    p_r_emp_dsd_only = weighted_median(p_act["ri_dsd_only"].to_numpy(dtype=float), p_act["n"].to_numpy(dtype=float))
    p_r_emp_bal = study_balanced_r_emp(p_act, "study_id", "ri_raw")
    r_r_emp_bal = study_balanced_r_emp(r_act, "study_id", "ri_raw")

    p_arm = compute_arm_effects(p_act)
    r_arm = compute_arm_effects(r_act)
    p_c, p_dups = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design")
    r_c, r_dups = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design")
    p_ext = build_extreme_contrasts(p_act, "sets.week.fractional", True, "design")
    r_ext = build_extreme_contrasts(r_act, "avg.rir", False, "within.between.design")

    # Align median CV_pre to included multi-arm contrast studies (and keep all-active values for transparency)
    p_inc_ids = set(p_c["study_id"].astype(str).unique())
    r_inc_ids = set(r_c["study_id"].astype(str).unique())
    p_inc_arms = p_act[p_act["study_id"].astype(str).isin(p_inc_ids)]
    r_inc_arms = r_act[r_act["study_id"].astype(str).isin(r_inc_ids)]
    p_cv_med = float((p_inc_arms["pre.sd"] / p_inc_arms["pre.mean"]).median())
    r_cv_med = float((r_inc_arms["pre.sd"] / r_inc_arms["pre.mean"]).median())
    p_cv_by_dim = {k: float((g["pre.sd"] / g["pre.mean"]).median()) for k, g in p_inc_arms.groupby("outcome_dim")}
    r_cv_by_dim = {k: float((g["pre.sd"] / g["pre.mean"]).median()) for k, g in r_inc_arms.groupby("outcome_dim")}

    p_c.to_csv(TABLES_DIR / "pelland_contrasts.csv", index=False)
    r_c.to_csv(TABLES_DIR / "robinson_contrasts.csv", index=False)
    p_arm.to_csv(TABLES_DIR / "pelland_arms.csv", index=False)
    r_arm.to_csv(TABLES_DIR / "robinson_arms.csv", index=False)

    table_s1 = build_table_s1(p_act, r_act, p_c, r_c)
    table_s1.to_csv(TABLES_DIR / "table_s1_study_characteristics.csv", index=False)

    summary: dict[str, Any] = {
        "meta": {
            "pelland_r_emp": p_r_emp,
            "pelland_r_emp_delta_sd_only": p_r_emp_dsd_only,
            "pelland_r_emp_delta_sd_only_n": int(p_act["ri_dsd_only"].notna().sum()),
            "pelland_r_emp_study_balanced": p_r_emp_bal,
            "pelland_r_valid_n": int(p_act["ri_raw"].notna().sum()),
            "pelland_r_by_dim": p_r_dim_map, "pelland_r_by_dim_n": p_r_dim_n,
            "pelland_controls_excluded": int(len(p_ctrl)),
            "robinson_r_emp": r_r_emp,
            "robinson_r_emp_study_balanced": r_r_emp_bal,
            "robinson_r_valid_n": int(r_act["ri_raw"].notna().sum()),
            "robinson_r_by_dim": r_r_dim_map, "robinson_r_by_dim_n": r_r_dim_n,
            "pelland_cv_pre_median": p_cv_med, "pelland_cv_pre_median_all_active": p_cv_med_all,
            "robinson_cv_pre_median": r_cv_med, "robinson_cv_pre_median_all_active": r_cv_med_all,
            "pelland_cv_by_dim": p_cv_by_dim, "pelland_cv_by_dim_all_active": p_cv_by_dim_all,
            "robinson_cv_by_dim": r_cv_by_dim, "robinson_cv_by_dim_all_active": r_cv_by_dim_all,
            "pelland_duplicate_arm_rows": p_dups, "robinson_duplicate_arm_rows": r_dups,
            "pelland_J": int(p_c["study_id"].nunique()), "pelland_k": int(len(p_c)),
            "robinson_J": int(r_c["study_id"].nunique()), "robinson_k": int(len(r_c)),
            "robinson_J_lab": int(r_c["lab_id"].nunique()),
            "pelland_n_paired_contrasts": int(p_c["is_paired_limbs"].sum()),
            "robinson_n_paired_contrasts": int(r_c["is_paired_limbs"].sum()),
            "pelland_median_abs_delta_dose": float(p_c["abs_delta_dose"].median()),
            "pelland_min_abs_delta_dose": float(p_c["abs_delta_dose"].min()),
            "pelland_max_abs_delta_dose": float(p_c["abs_delta_dose"].max()),
            "robinson_median_abs_delta_dose": float(r_c["abs_delta_dose"].median()),
            "robinson_min_abs_delta_dose": float(r_c["abs_delta_dose"].min()),
            "robinson_max_abs_delta_dose": float(r_c["abs_delta_dose"].max()),
        },
        "primary": {"pelland": {}, "robinson": {}},
        "extreme_arm": {"pelland": {}, "robinson": {}},
        "ancova": {"pelland": {}, "robinson": {}},
        "delta_sd_direct": {},
        "implied_excess_sd_ir_pct": {},
        "dose_origin_regression": {},
        "protocol_sec5_arm_continuous": {},
        "hypotheses": {},
        "hypotheses_d_lnVR": {},
        "mean_variance_regression": {},
        "arm_buckets": {},
        "sensitivity_d_lnCVR": {"pelland": [], "robinson": []},
        "sensitivity_d_lnVR": {"pelland": [], "robinson": []},
    }

    for metric in ["lnVR_post", "lnCVR_post", "d_lnVR", "d_lnCVR", "d_lnRR"]:
        summary["primary"]["pelland"][metric] = fit_c(p_c, metric)
        summary["primary"]["robinson"][metric] = fit_c(r_c, metric)
        summary["extreme_arm"]["pelland"][metric] = fit_c(p_ext, metric)
        summary["extreme_arm"]["robinson"][metric] = fit_c(r_ext, metric)

    # Conditional ANCOVA sensitivity (lnVR_post ~ 1 + lnVR_pre; lnCVR_post ~ 1 + lnCVR_pre with V_cond = (1-r^4)*S_post)
    for ds, df_c, rv in [("pelland", p_c, p_r_emp), ("robinson", r_c, r_r_emp)]:
        summary["ancova"][ds]["lnVR"] = fit_ancova(df_c, "lnVR_post", "lnVR_pre", r_val=rv)
        summary["ancova"][ds]["lnCVR"] = fit_ancova(df_c, "lnCVR_post", "lnCVR_pre", r_val=rv)

    # Implied excess SD_IR bounds (overall and dimensionality-stratified, on Delta-lnVR scale)
    p_u = summary["primary"]["pelland"]["d_lnVR"]["ci_high"]
    r_u = summary["primary"]["robinson"]["d_lnVR"]["ci_high"]
    p_u_1d = fit_c(p_c[p_c["outcome_dim"] == "1D_thickness"], "d_lnVR")["ci_high"]
    p_u_2d = fit_c(p_c[p_c["outcome_dim"] == "2D_CSA_or_3D_vol"], "d_lnVR")["ci_high"]
    r_u_1d = fit_c(r_c[r_c["outcome_dim"] == "1D_thickness"], "d_lnVR")["ci_high"]
    r_u_2d = fit_c(r_c[r_c["outcome_dim"] == "2D_CSA_or_3D_vol"], "d_lnVR")["ci_high"]

    summary["implied_excess_sd_ir_pct"] = {
        "pelland_overall_d_lnVR_upper": implied_excess_sd_ir_pct(p_cv_med, p_u),
        "pelland_1D_using_overall_U": implied_excess_sd_ir_pct(p_cv_by_dim["1D_thickness"], p_u),
        "pelland_2D3D_using_overall_U": implied_excess_sd_ir_pct(p_cv_by_dim["2D_CSA_or_3D_vol"], p_u),
        "pelland_1D_using_subset_U": implied_excess_sd_ir_pct(p_cv_by_dim["1D_thickness"], p_u_1d),
        "pelland_2D3D_using_subset_U": implied_excess_sd_ir_pct(p_cv_by_dim["2D_CSA_or_3D_vol"], p_u_2d),
        "robinson_overall_d_lnVR_upper": implied_excess_sd_ir_pct(r_cv_med, r_u),
        "robinson_1D_using_overall_U": implied_excess_sd_ir_pct(r_cv_by_dim["1D_thickness"], r_u),
        "robinson_2D3D_using_overall_U": implied_excess_sd_ir_pct(r_cv_by_dim["2D_CSA_or_3D_vol"], r_u),
        "robinson_1D_using_subset_U": implied_excess_sd_ir_pct(r_cv_by_dim["1D_thickness"], r_u_1d),
        "robinson_2D3D_using_subset_U": implied_excess_sd_ir_pct(r_cv_by_dim["2D_CSA_or_3D_vol"], r_u_2d),
        "delta_lnVR_for_2pct_excess_pelland": float(np.log(np.sqrt(p_cv_med ** 2 + 0.02 ** 2) / p_cv_med)),
        "delta_lnVR_for_3pct_excess_pelland": float(np.log(np.sqrt(p_cv_med ** 2 + 0.03 ** 2) / p_cv_med)),
        "delta_lnVR_for_2pct_excess_robinson": float(np.log(np.sqrt(r_cv_med ** 2 + 0.02 ** 2) / r_cv_med)),
        "delta_lnVR_for_3pct_excess_robinson": float(np.log(np.sqrt(r_cv_med ** 2 + 0.03 ** 2) / r_cv_med)),
    }

    # Direct change-score SD ratio
    summary["delta_sd_direct"]["pelland"] = fit_c(p_c[p_c["lnVR_delta"].notna()], "lnVR_delta")
    summary["delta_sd_direct"]["robinson"] = fit_c(r_c[r_c["lnVR_delta"].notna()], "lnVR_delta")

    # Through-the-origin dose-standardized regressions (Delta-dose = 0 -> 0)
    Xp_o = (p_c["abs_delta_dose"].to_numpy() / 10.0)[:, None]
    Xp_log2 = np.log2(p_c["dose_high"].to_numpy() / p_c["dose_low"].to_numpy())[:, None]
    Xr_o = (r_c["abs_delta_dose"].to_numpy() / 3.0)[:, None]
    summary["dose_origin_regression"]["pelland_d_lnVR_per_10sets"] = fit_c(p_c, "d_lnVR", X=Xp_o, param_index=0)
    summary["dose_origin_regression"]["pelland_d_lnCVR_per_10sets"] = fit_c(p_c, "d_lnCVR", X=Xp_o, param_index=0)
    summary["dose_origin_regression"]["pelland_d_lnVR_per_doubling"] = fit_c(p_c, "d_lnVR", X=Xp_log2, param_index=0)
    summary["dose_origin_regression"]["pelland_d_lnCVR_per_doubling"] = fit_c(p_c, "d_lnCVR", X=Xp_log2, param_index=0)
    summary["dose_origin_regression"]["robinson_d_lnVR_per_3rir"] = fit_c(r_c, "d_lnVR", X=Xr_o, param_index=0)
    summary["dose_origin_regression"]["robinson_d_lnCVR_per_3rir"] = fit_c(r_c, "d_lnCVR", X=Xr_o, param_index=0)

    # Continuous arm-level regressions with sampling covariance blocked strictly by arm_uid
    X_pa = np.column_stack([
        np.ones(len(p_arm)),
        p_arm["sets.week.fractional"].to_numpy(dtype=float) / 10.0,
        p_arm["weeks"].to_numpy(dtype=float) / 10.0,
        (p_arm["train.status"].str.lower() == "trained").astype(float).to_numpy(),
    ])
    X_ra = np.column_stack([
        np.ones(len(r_arm)),
        -r_arm["avg.rir"].to_numpy(dtype=float) / 3.0,
        r_arm["weeks"].to_numpy(dtype=float) / 10.0,
        (r_arm["train.status"].str.lower() == "trained").astype(float).to_numpy(),
    ])
    summary["protocol_sec5_arm_continuous"]["pelland_lnVR_per_10sets"] = fit_arm_meta(p_arm, "lnVR_paired", "v_lnVR_paired", X=X_pa, param_index=1)
    summary["protocol_sec5_arm_continuous"]["pelland_lnCVR_per_10sets"] = fit_arm_meta(p_arm, "lnCVR_paired", "v_lnCVR_paired", X=X_pa, param_index=1)
    summary["protocol_sec5_arm_continuous"]["robinson_lnVR_per_3rir"] = fit_arm_meta(r_arm, "lnVR_paired", "v_lnVR_paired", X=X_ra, param_index=1)
    summary["protocol_sec5_arm_continuous"]["robinson_lnCVR_per_3rir"] = fit_arm_meta(r_arm, "lnCVR_paired", "v_lnCVR_paired", X=X_ra, param_index=1)

    # H1-H4 symmetrically on BOTH d_lnCVR and d_lnVR
    p_cross18 = p_c[(p_c["dose_high"] >= 18) & (p_c["dose_low"] < 18)]
    p_le15 = p_c[p_c["dose_high"] <= 15]
    p_h1_both = p_c[((p_c["dose_high"] >= 18) & (p_c["dose_low"] < 18)) | (p_c["dose_high"] <= 15)]
    summary["meta"]["pelland_h1_intermediate_contrasts"] = int(len(p_c) - len(p_h1_both))
    X_h1 = np.column_stack([np.ones(len(p_h1_both)), ((p_h1_both["dose_high"] >= 18) & (p_h1_both["dose_low"] < 18)).astype(float).to_numpy()])

    r_fat_direct = build_direct_rir_fatigue_pairs(r_act, hi_max=1.0, lo_min=2.0, lo_max=5.0, lo_strict_gt=False)
    r_fat_direct.to_csv(TABLES_DIR / "robinson_h2_direct_pairs.csv", index=False)
    r_fat_0_2 = build_direct_rir_fatigue_pairs(r_act, hi_max=2.0, lo_min=2.0, lo_max=5.0, lo_strict_gt=True)
    r_fat_0_2.to_csv(TABLES_DIR / "robinson_h2_0_2_pairs.csv", index=False)
    r_fat_no_n3 = r_fat_direct[(r_fat_direct["n_high"] > 3) & (r_fat_direct["n_low"] > 3)]
    summary["meta"]["robinson_h2_excluded_1_to_2_rir_arms"] = int(((r_act["avg.rir"] > 1.0) & (r_act["avg.rir"] < 2.0)).sum())

    X_sw = np.column_stack([np.ones(len(p_c)), p_c["swelling_safe_72h"].astype(float).to_numpy()])

    for out_key, target_dict in [("d_lnCVR", summary["hypotheses"]), ("d_lnVR", summary["hypotheses_d_lnVR"])]:
        target_dict["H1_volume_cross_18"] = fit_c(p_cross18, out_key)
        target_dict["H1_volume_within_le15"] = fit_c(p_le15, out_key)
        target_dict["H1_cross18_minus_le15"] = fit_c(p_h1_both, out_key, X=X_h1, param_index=1)

        target_dict["H2_rir_fatigue_direct_0_1_vs_2_5"] = fit_c(r_fat_direct, out_key)
        target_dict["H2_rir_fatigue_0_2_vs_gt2_5"] = fit_c(r_fat_0_2, out_key)
        target_dict["H2_rir_fatigue_direct_excl_n3"] = fit_c(r_fat_no_n3, out_key)
        target_dict["H2_rir_strict_0_vs_gt0"] = fit_c(r_c[(r_c["dose_high"] == 0.0) & (r_c["dose_low"] > 0.0)], out_key)
        target_dict["H2_rir_stim_le5_vs_gt5"] = fit_c(r_c[(r_c["dose_high"] <= 5.0) & (r_c["dose_low"] > 5.0)], out_key)

        target_dict["H3_pelland_ge72h"] = fit_c(p_c[p_c["swelling_safe_72h"]], out_key)
        target_dict["H3_pelland_lt72h_known"] = fit_c(p_c[(~p_c["swelling_safe_72h"]) & (~p_c["swelling_not_reported"])], out_key)
        target_dict["H3_pelland_not_reported"] = fit_c(p_c[p_c["swelling_not_reported"]], out_key)
        target_dict["H3_pelland_72h_vs_other"] = fit_c(p_c, out_key, X=X_sw, param_index=1)
        p_h3_known = p_c[~p_c["swelling_not_reported"]]
        X_sw_k = np.column_stack([np.ones(len(p_h3_known)), p_h3_known["swelling_safe_72h"].astype(float).to_numpy()])
        target_dict["H3_pelland_72h_vs_lt72h_known"] = fit_c(p_h3_known, out_key, X=X_sw_k, param_index=1)

        for ds_name, df_c in [("pelland", p_c), ("robinson", r_c)]:
            target_dict[f"H4_{ds_name}_trained"] = fit_c(df_c[df_c["train_status"] == "trained"], out_key)
            target_dict[f"H4_{ds_name}_untrained"] = fit_c(df_c[df_c["train_status"] == "untrained"], out_key)
            X_tr = np.column_stack([np.ones(len(df_c)), (df_c["train_status"] == "trained").astype(float).to_numpy()])
            target_dict[f"H4_{ds_name}_trained_minus_untrained"] = fit_c(df_c, out_key, X=X_tr, param_index=1)

    # Explicit-dummy FE mean-variance regression (symmetric CR2) + excl. Robinson 2022 n=3 arm
    summary["mean_variance_regression"]["pelland_per_10sets"] = arm_mean_variance_regression(p_act, "sets.week.fractional", 10.0)
    summary["mean_variance_regression"]["robinson_per_3rir"] = arm_mean_variance_regression(r_act, "avg.rir", -3.0)
    summary["mean_variance_regression"]["robinson_per_3rir_excl_n3"] = arm_mean_variance_regression(r_act[r_act["n"] > 3], "avg.rir", -3.0)

    # Arm buckets with sampling covariance blocked strictly by arm_uid
    for label, mask in [
        ("<=5", p_arm["sets.week.fractional"] <= 5),
        ("6-15", (p_arm["sets.week.fractional"] > 5) & (p_arm["sets.week.fractional"] <= 15)),
        ("16-17", (p_arm["sets.week.fractional"] > 15) & (p_arm["sets.week.fractional"] < 18)),
        (">=18", p_arm["sets.week.fractional"] >= 18),
    ]:
        sub = p_arm[mask]
        summary["arm_buckets"].setdefault("pelland", []).append({
            "bucket": label,
            "lnRR": fit_arm_meta(sub, "lnRR_paired", "v_lnRR_paired"),
            "lnVR": fit_arm_meta(sub, "lnVR_paired", "v_lnVR_paired"),
            "lnCVR": fit_arm_meta(sub, "lnCVR_paired", "v_lnCVR_paired"),
        })
    for label, mask in [
        ("0 RIR", r_arm["avg.rir"] == 0),
        ("0.1-2 RIR", (r_arm["avg.rir"] > 0) & (r_arm["avg.rir"] <= 2)),
        ("2.1-5 RIR", (r_arm["avg.rir"] > 2) & (r_arm["avg.rir"] <= 5)),
        ("5.1-10 RIR", (r_arm["avg.rir"] > 5) & (r_arm["avg.rir"] <= 10)),
        (">10 RIR", r_arm["avg.rir"] > 10),
    ]:
        sub = r_arm[mask]
        summary["arm_buckets"].setdefault("robinson", []).append({
            "bucket": label,
            "lnRR": fit_arm_meta(sub, "lnRR_paired", "v_lnRR_paired"),
            "lnVR": fit_arm_meta(sub, "lnVR_paired", "v_lnVR_paired"),
            "lnCVR": fit_arm_meta(sub, "lnCVR_paired", "v_lnCVR_paired"),
        })

    # Sensitivity tables for BOTH d_lnCVR and d_lnVR (including modality-stratified r & row-level r)
    # Additional ES-7 sensitivity subsets
    p_vol_only_ids = set(p_act.loc[p_act["study.volume.frequency.both"].astype(str).str.strip().str.lower() == "volume", "study_id"].astype(str))
    p_c_direct, _ = build_common_ref_contrasts(p_act[p_act["sets.week.direct"].notna() & (p_act["sets.week.direct"] > 0)], "sets.week.direct", True, "design")
    p_c_all, _ = build_common_ref_contrasts(p_act[p_act["sets.week.all"].notna() & (p_act["sets.week.all"] > 0)], "sets.week.all", True, "design")
    r_no_alt_ids = set(r_act.loc[r_act["alternative.set.structure"].astype(str).str.strip().str.lower() == "no", "study_id"].astype(str))

    p_c_rdim, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design", r_col="ri_dim")
    p_c_rrow, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design", r_col="ri_row_wins")
    p_specs = [
        ("Primary (Common-ref, r=emp)", p_c),
        ("Extreme-arm (zero shared arms)", p_ext),
        ("Between-subject only", p_c[p_c["design"] == "between"]),
        ("Arm n ≥ 8 only", p_c[(p_c["n_high"] >= 8) & (p_c["n_low"] >= 8)]),
        ("Arm n ≥ 12 only", p_c[(p_c["n_high"] >= 12) & (p_c["n_low"] >= 12)]),
        ("Whole-muscle imaging only", p_c[p_c["whole_muscle"]]),
        ("1D Muscle thickness only", p_c[p_c["outcome_dim"] == "1D_thickness"]),
        ("2D CSA / 3D Volume only", p_c[p_c["outcome_dim"] == "2D_CSA_or_3D_vol"]),
        ("≥72h post-session only", p_c[p_c["swelling_safe_72h"]]),
        ("Volume-only trials", p_c[p_c["study_id"].isin(p_vol_only_ids)]),
        ("Direct sets only", p_c_direct),
        ("All (unweighted) sets", p_c_all),
        ("Excl. Bickel (2011)", p_c[p_c["study_id"] != "70"]),
        ("Modality-stratified r", p_c_rdim),
        ("Row-level r (winsorized)", p_c_rrow),
    ]
    for label, sub in p_specs:
        summary["sensitivity_d_lnCVR"]["pelland"].append({"spec": label, **fit_c(sub, "d_lnCVR")})
        summary["sensitivity_d_lnVR"]["pelland"].append({"spec": label, **fit_c(sub, "d_lnVR")})
    for r_val in [0.50, 0.70, 0.85, 0.95]:
        c_r, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design", r_override=r_val)
        summary["sensitivity_d_lnCVR"]["pelland"].append({"spec": f"r = {r_val:.2f}", **fit_c(c_r, "d_lnCVR")})
        summary["sensitivity_d_lnVR"]["pelland"].append({"spec": f"r = {r_val:.2f}", **fit_c(c_r, "d_lnVR")})

    r_c_rdim, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design", r_col="ri_dim")
    r_c_rrow, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design", r_col="ri_row_wins")
    r_specs = [
        ("Primary (Common-ref, r=emp)", r_c),
        ("Extreme-arm (zero shared arms)", r_ext),
        ("Between-subject only", r_c[r_c["design"] == "between"]),
        ("Arm n ≥ 8 only", r_c[(r_c["n_high"] >= 8) & (r_c["n_low"] >= 8)]),
        ("Arm n ≥ 12 only", r_c[(r_c["n_high"] >= 12) & (r_c["n_low"] >= 12)]),
        ("Whole-muscle imaging only", r_c[r_c["whole_muscle"]]),
        ("1D Muscle thickness only", r_c[r_c["outcome_dim"] == "1D_thickness"]),
        ("2D CSA / 3D Volume only", r_c[r_c["outcome_dim"] == "2D_CSA_or_3D_vol"]),
        ("Set-equated only", r_c[r_c["set_rep_equated"] == "set"]),
        ("Rep-equated only", r_c[r_c["set_rep_equated"] == "rep"]),
        ("Excl. alt. set structures", r_c[r_c["study_id"].isin(r_no_alt_ids)]),
        ("Modality-stratified r", r_c_rdim),
        ("Row-level r (winsorized)", r_c_rrow),
    ]
    for label, sub in r_specs:
        summary["sensitivity_d_lnCVR"]["robinson"].append({"spec": label, **fit_c(sub, "d_lnCVR")})
        summary["sensitivity_d_lnVR"]["robinson"].append({"spec": label, **fit_c(sub, "d_lnVR")})
    for r_val in [0.50, 0.70, 0.85, 0.95]:
        c_r, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design", r_override=r_val)
        summary["sensitivity_d_lnCVR"]["robinson"].append({"spec": f"r = {r_val:.2f}", **fit_c(c_r, "d_lnCVR")})
        summary["sensitivity_d_lnVR"]["robinson"].append({"spec": f"r = {r_val:.2f}", **fit_c(c_r, "d_lnVR")})

    summary["loso"] = {
        "pelland_d_lnVR": run_loso(p_c, "d_lnVR"),
        "pelland_d_lnCVR": run_loso(p_c, "d_lnCVR"),
        "robinson_d_lnVR": run_loso(r_c, "d_lnVR"),
        "robinson_d_lnCVR": run_loso(r_c, "d_lnCVR"),
    }

    # Programmatic study overlap check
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
    print(f"Pelland: J={summary['meta']['pelland_J']}, k={summary['meta']['pelland_k']}, r_emp={p_r_emp:.4f} (active n={summary['meta']['pelland_r_valid_n']}), CV_pre={p_cv_med:.4f}")
    print(f"Robinson: J={summary['meta']['robinson_J']}, k={summary['meta']['robinson_k']}, r_emp={r_r_emp:.4f} (n={summary['meta']['robinson_r_valid_n']}), CV_pre={r_cv_med:.4f}")
    for ds in ["pelland", "robinson"]:
        print(f"\n--- PRIMARY ({ds.upper()}) ---")
        for m in ["lnVR_post", "lnCVR_post", "d_lnVR", "d_lnCVR", "d_lnRR"]:
            r = summary["primary"][ds][m]
            print(f"  {m:10s}: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}] (df={r['df_satt']:.2f}, p={r['p_value']:.4f}, tau_s2={r['tau2_study']:.4f}, tau_w2={r['tau2_within']:.4f}, tau={r['tau_total']:.3f}, I2={r['I2_total']:.1f}%)")
    print("\n--- ANCOVA (lnVR_post ~ lnVR_pre) ---")
    for ds in ["pelland", "robinson"]:
        a = summary["ancova"][ds]["lnVR"]
        print(f"  {ds:8s}: icpt={a['intercept']['est']:+.4f} [{a['intercept']['ci_low']:+.4f}, {a['intercept']['ci_high']:+.4f}] p={a['intercept']['p_value']:.4f} | beta_pre={a['beta_pre']['est']:+.4f} (p={a['beta_pre']['p_value']:.4f}, r_eff={a['implied_r_eff']:.3f})")
    print("\n--- EXCESS SD_IR (%) ---")
    for k, val in summary["implied_excess_sd_ir_pct"].items():
        print(f"  {k:36s}: {val:.4f}")


if __name__ == "__main__":
    main()
