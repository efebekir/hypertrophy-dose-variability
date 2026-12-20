"""Revision 2: Dose-dependent meta-analysis of variation (lnVR / lnCVR) on muscle hypertrophy.

Upgrades from v1 (per adversarial statistical review):
  - Bell-McCaffrey / Pustejovsky-Tipton CR2 sandwich SEs + exact Satterthwaite df
  - Non-redundant common-reference contrasts with exact analytical shared-reference covariance
  - Co-primary extreme-arm (zero shared arms) & between-subject parallel specifications
  - Multi-start REML + fallback (no silent failure), reporting tau^2, I^2, and 95% prediction intervals
  - Exact t-quantile CI->SE conversion & uniform pooled empirical r (with row-level r sensitivity)
  - Baseline-variance dilution: implied max SD_IR (% baseline size) & direct change-score lnVR_delta
  - Fixed arm-based FE mean-variance regression (dose-varying studies only, bias-corrected ln(s), CR2)
  - Full protocol §4.2 dose-difference regressions & §5 continuous arm-level regressions
"""

from __future__ import annotations

import json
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
    v, w = values[mask], weights[mask]
    if len(v) == 0:
        return float("nan")
    order = np.argsort(v)
    v, w = v[order], w[order]
    cum = np.cumsum(w) / np.sum(w)
    return float(v[np.searchsorted(cum, 0.5)])


def implied_sd_ir_pct(cv_pre: float, upper_bound_log: float) -> float:
    """Implied max SD_IR (% of baseline muscle size) at upper CI bound U, assuming baseline-response independence."""
    if not (np.isfinite(cv_pre) and np.isfinite(upper_bound_log)):
        return float("nan")
    val = np.exp(2.0 * upper_bound_log) - 1.0
    if val <= 0.0:
        return 0.0
    return float(cv_pre * np.sqrt(val) * 100.0)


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
    """Build per-study index lists and sampling covariance blocks S_j.

    Pairs sharing the exact same (study, measure, ref_group) key receive exact analytical
    shared-reference covariance `shared_cov`; distinct measures within a study receive
    CHE working correlation `rho * sqrt(v_a * v_b)`.
    """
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
                        # Exact shared-reference covariance (clamped to valid PSD correlation < 0.99)
                        cov_ab = float(min(scov_i[a], scov_i[b]))
                        max_cov = 0.99 * float(np.sqrt(vi[a] * vi[b]))
                        cov_ab = min(cov_ab, max_cov)
                        S[a, b] = cov_ab
                        S[b, a] = cov_ab
        # Ensure strict positive definiteness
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
    """CHE-REML meta-analysis with exact Bell-McCaffrey / Pustejovsky-Tipton CR2 SEs and Satterthwaite df."""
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
            "ci90_low": float("nan"), "ci90_high": float("nan"),
            "p_value": float("nan"),
            "tau2_study": float("nan"), "tau2_within": float("nan"),
            "tau_total": float("nan"), "I2_total": float("nan"),
            "pi_low": float("nan"), "pi_high": float("nan"),
            "converged": False,
        }

    blocks, S_blocks = build_sampling_blocks(v, clusters, rho=rho, shared_keys=shared_keys, shared_cov=shared_cov)

    def build_V_blocks(tau2_s: float, tau2_w: float) -> list[np.ndarray]:
        V_list = []
        for S_b in S_blocks:
            m = S_b.shape[0]
            V_b = S_b + tau2_s * np.ones((m, m)) + tau2_w * np.eye(m)
            V_list.append(V_b)
        return V_list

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
        quad = 0.0
        for idx, V_inv in zip(blocks, V_invs):
            r_vec = y[idx] - X[idx] @ beta
            quad += float(r_vec.T @ V_inv @ r_vec)
        return 0.5 * (logdet_V + ld_x + quad)

    # Multi-start REML optimization with Powell fallback
    best_res = None
    for x0 in [np.array([-10.0, -10.0]), np.array([-4.0, -6.0]), np.array([-6.0, -4.0])]:
        res = optimize.minimize(neg_reml, x0=x0, method="L-BFGS-B", bounds=[(-23.0, 2.0), (-23.0, 2.0)])
        if res.success and (best_res is None or res.fun < best_res.fun):
            best_res = res
    if best_res is None or not best_res.success:
        res_p = optimize.minimize(neg_reml, x0=np.array([-6.0, -6.0]), method="Powell", bounds=[(-23.0, 2.0), (-23.0, 2.0)])
        if res_p.success:
            best_res = res_p

    converged = bool(best_res is not None and best_res.success)
    if not converged:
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

    # Exact CR2 adjustment matrices A_j and Satterthwaite df
    c_vec = np.zeros(p)
    c_vec[param_index] = 1.0
    cM = c_vec @ M  # (p,)

    meat = np.zeros((p, p))
    L_list: list[np.ndarray] = []
    LX_list: list[np.ndarray] = []
    LVL_diag = np.zeros(J)

    for j, (idx, V_b, W_b) in enumerate(zip(blocks, V_list, V_invs)):
        Xi = X[idx]
        ei = y[idx] - Xi @ beta
        U_j = _sym_sqrt(V_b)
        U_j_inv = _sym_inv_sqrt(V_b)
        P_jj = V_b - Xi @ M @ Xi.T
        B_j = U_j_inv @ P_jj @ U_j_inv
        A_j = U_j @ _sym_inv_sqrt(B_j) @ U_j_inv

        u_j = Xi.T @ W_b @ (A_j @ ei)
        meat += np.outer(u_j, u_j)

        L_j = cM @ Xi.T @ W_b @ A_j  # (m_j,)
        L_list.append(L_j)
        LX_list.append(L_j @ Xi)     # (p,)
        LVL_diag[j] = float(L_j @ V_b @ L_j)

    cov_cr2 = M @ meat @ M
    est = float(beta[param_index])
    se = float(np.sqrt(max(cov_cr2[param_index, param_index], 1e-16)))

    # G_jk = delta_jk * (L_j V_j L_j^T) - (L_j X_j) M (L_k X_k)^T
    LX_mat = np.vstack(LX_list)  # (J, p)
    G = np.diag(LVL_diag) - (LX_mat @ M @ LX_mat.T)
    tr_G = float(np.trace(G))
    tr_G2 = float(np.sum(G * G))
    df_satt = float(max((tr_G ** 2) / max(tr_G2, 1e-16), 1.0))

    t95 = float(stats.t.ppf(0.975, df=df_satt))
    t90 = float(stats.t.ppf(0.95, df=df_satt))
    ci_low, ci_high = est - t95 * se, est + t95 * se
    ci90_low, ci90_high = est - t90 * se, est + t90 * se
    p_val = float(2.0 * (1.0 - stats.t.cdf(abs(est / se), df=df_satt)))

    tau2_tot = tau2_s + tau2_w
    tau_tot = float(np.sqrt(tau2_tot))
    # Higgins & Thompson typical sampling variance for I^2
    w_typ = 1.0 / v
    s2_typ = float((k - 1) * np.sum(w_typ) / max(np.sum(w_typ) ** 2 - np.sum(w_typ ** 2), 1e-16))
    i2_tot = float(100.0 * tau2_tot / (tau2_tot + s2_typ)) if (tau2_tot + s2_typ) > 0 else 0.0
    pi_half = t95 * float(np.sqrt(se ** 2 + tau2_tot))

    return {
        "k": int(k),
        "J": int(J),
        "df_satt": df_satt,
        "est": est,
        "se": se,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "ci90_low": ci90_low,
        "ci90_high": ci90_high,
        "p_value": p_val,
        "tau2_study": tau2_s,
        "tau2_within": tau2_w,
        "tau_total": tau_tot,
        "I2_total": i2_tot,
        "pi_low": est - pi_half,
        "pi_high": est + pi_half,
        "converged": converged,
    }


def load_pelland() -> tuple[pd.DataFrame, pd.DataFrame, float]:
    df = pd.read_excel(PELLAND_XLSX, sheet_name="Data")
    hyp = df[df["outcome"] == "Hypertrophy"].copy()

    hyp["pre.sd"] = hyp["pre.sd"].where(hyp["pre.sd"].notna(), hyp["pre.se"] * np.sqrt(hyp["n"]))
    hyp["post.sd"] = hyp["post.sd"].where(hyp["post.sd"].notna(), hyp["post.se"] * np.sqrt(hyp["n"]))

    # Recover delta.sd using exact t-quantile for CI -> SE
    delta_t = hyp["delta.t.value"].copy()
    if "delta.p.value" in hyp.columns:
        p_t = stats.t.ppf(1.0 - pd.to_numeric(hyp["delta.p.value"], errors="coerce") / 2.0, df=hyp["n"] - 1)
        delta_t = delta_t.where(delta_t.notna(), p_t)
    delta_se = hyp["delta.se"].copy()
    num = hyp["delta.mean"].where(hyp["delta.mean"].notna(), hyp["post.mean"] - hyp["pre.mean"])
    delta_se = delta_se.where(delta_se.notna(), np.abs(num / delta_t))
    if "delta.ci.upper" in hyp.columns and "delta.ci.lower" in hyp.columns:
        t_crit_ci = 2.0 * stats.t.ppf(0.975, df=hyp["n"] - 1)
        delta_se = delta_se.where(delta_se.notna(), (hyp["delta.ci.upper"] - hyp["delta.ci.lower"]) / t_crit_ci)
    delta_sd = hyp["delta.sd"].where(hyp["delta.sd"].notna(), delta_se * np.sqrt(hyp["n"]))
    hyp["delta_sd_rec"] = delta_sd

    ri = (hyp["pre.sd"] ** 2 + hyp["post.sd"] ** 2 - delta_sd ** 2) / (2.0 * hyp["pre.sd"] * hyp["post.sd"])
    ri = ri.where((ri > -1.0) & (ri < 1.0))
    r_emp = weighted_median(ri.to_numpy(dtype=float), hyp["n"].to_numpy(dtype=float))
    hyp["ri_row_wins"] = ri.clip(0.0, 0.95).fillna(r_emp)
    hyp["ri_emp"] = r_emp  # uniform pooled r as primary

    complete = (
        (hyp["n"] > 2) & (hyp["pre.mean"] > 0) & (hyp["post.mean"] > 0)
        & (hyp["pre.sd"] > 0) & (hyp["post.sd"] > 0)
    )
    hyp = hyp[complete].copy()
    hrs = hyp["hypertrophy.measure.hours"].astype(str).str.strip()
    hyp["swelling_safe_72h"] = hrs.isin(SWEL_72H_VALUES)
    hyp["swelling_not_reported"] = hrs.str.lower().isin(["not reported", "nan", "none", ""])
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
    hyp["delta_sd_rec"] = hyp["delta.sd"].copy()

    ri = (hyp["pre.sd"] ** 2 + hyp["post.sd"] ** 2 - hyp["delta_sd_rec"] ** 2) / (2.0 * hyp["pre.sd"] * hyp["post.sd"])
    ri = ri.where((ri > -1.0) & (ri < 1.0))
    r_emp = weighted_median(ri.to_numpy(dtype=float), hyp["n"].to_numpy(dtype=float))
    hyp["ri_row_wins"] = ri.clip(0.0, 0.95).fillna(r_emp)
    hyp["ri_emp"] = r_emp  # uniform pooled r as primary

    complete = (
        (hyp["n"] > 2) & (hyp["pre.mean"] > 0) & (hyp["post.mean"] > 0)
        & (hyp["pre.sd"] > 0) & (hyp["post.sd"] > 0)
    )
    hyp = hyp[complete].copy()
    m_low = hyp["measure"].astype(str).str.lower()
    hyp["whole_muscle"] = ~(m_low.str.contains("biopsy") | m_low.str.contains("biospy") | m_low.str.contains("fiber"))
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
    is_within = design_str != "between"
    sd_mult = (1.0 - r_limb ** 2) if (is_within and r_limb > 0) else 1.0
    m_mult = (1.0 - r_limb) if (is_within and r_limb > 0) else 1.0

    bc = 1.0 / (2.0 * (n1 - 1.0)) - 1.0 / (2.0 * (n2 - 1.0))
    lnVR_post = np.log(s1_post / s2_post) + bc
    v_lnVR_post = sd_mult * (1.0 / (2.0 * (n1 - 1.0)) + 1.0 / (2.0 * (n2 - 1.0)))
    cov_ref_lnVR_post = 1.0 / (2.0 * (n2 - 1.0))

    lnCVR_post = np.log(cv1_post / cv2_post) + bc
    v_lnCVR_post = m_mult * (cv1_post ** 2 / n1 + cv2_post ** 2 / n2) + v_lnVR_post
    cov_ref_lnCVR_post = cv2_post ** 2 / n2 + 1.0 / (2.0 * (n2 - 1.0))

    lnVR_pre = np.log(s1_pre / s2_pre) + bc
    lnCVR_pre = np.log(cv1_pre / cv2_pre) + bc

    d_lnVR = lnVR_post - lnVR_pre
    v_d_lnVR = sd_mult * ((1.0 - r1 ** 2) / (n1 - 1.0) + (1.0 - r2 ** 2) / (n2 - 1.0))
    cov_ref_d_lnVR = (1.0 - r2 ** 2) / (n2 - 1.0)

    v_rr1 = (cv1_pre ** 2 + cv1_post ** 2 - 2.0 * r1 * cv1_pre * cv1_post) / n1
    v_rr2 = (cv2_pre ** 2 + cv2_post ** 2 - 2.0 * r2 * cv2_pre * cv2_post) / n2
    d_lnRR = np.log(m1_post / m1_pre) - np.log(m2_post / m2_pre)
    v_d_lnRR = m_mult * (v_rr1 + v_rr2)
    cov_ref_d_lnRR = v_rr2

    d_lnCVR = lnCVR_post - lnCVR_pre
    v_d_lnCVR = v_d_lnRR + v_d_lnVR
    cov_ref_d_lnCVR = v_rr2 + cov_ref_d_lnVR

    # Direct change-score SD ratio (delta.sd)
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
        "n_high": n1,
        "n_low": n2,
        "lnVR_post": lnVR_post, "v_lnVR_post": v_lnVR_post, "cov_ref_lnVR_post": cov_ref_lnVR_post,
        "lnCVR_post": lnCVR_post, "v_lnCVR_post": v_lnCVR_post, "cov_ref_lnCVR_post": cov_ref_lnCVR_post,
        "lnVR_pre": lnVR_pre, "v_lnVR_pre": v_lnVR_post,
        "lnCVR_pre": lnCVR_pre, "v_lnCVR_pre": m_mult * (cv1_pre ** 2 / n1 + cv2_pre ** 2 / n2) + v_lnVR_post,
        "d_lnVR": d_lnVR, "v_d_lnVR": v_d_lnVR, "cov_ref_d_lnVR": cov_ref_d_lnVR,
        "d_lnCVR": d_lnCVR, "v_d_lnCVR": v_d_lnCVR, "cov_ref_d_lnCVR": cov_ref_d_lnCVR,
        "d_lnRR": d_lnRR, "v_d_lnRR": v_d_lnRR, "cov_ref_d_lnRR": cov_ref_d_lnRR,
        "lnVR_delta": lnVR_delta, "v_lnVR_delta": v_lnVR_delta,
    }


def build_common_ref_contrasts(
    df: pd.DataFrame, dose_col: str, higher_is_more_dose: bool, design_col: str,
    r_col: str = "ri_emp", r_override: float | None = None, r_limb: float = 0.0,
) -> tuple[pd.DataFrame, int]:
    """Form non-redundant common-reference contrasts (every higher-dose arm vs. cluster's lowest-dose ref arm)."""
    dup_count = int(df.duplicated(subset=["study_id", "measure", "group"]).sum())
    rows = []
    for (st, meas), g in df.groupby(["study_id", "measure"], sort=False):
        g_arms = g.drop_duplicates(subset=["group"]).copy()
        if g_arms[dose_col].nunique() < 2:
            continue
        g_arms["_n_neg"] = -g_arms["n"].astype(float)
        # Pick single lowest-dose reference arm deterministically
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
    """Keep ONLY the single highest-dose vs. lowest-dose arm per (study_id, measure) cluster."""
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


def arm_mean_variance_regression(df: pd.DataFrame, dose_col: str, dose_scale: float) -> dict[str, Any]:
    """Within study-measure FE WLS of bias-corrected ln(s_post) on ln(mean_post), ln(s_pre), ln(mean_pre), dose.

    Restricted strictly to dose-varying clusters (g[dose_col].nunique() >= 2), with CR2 + Satterthwaite df.
    """
    d = df.copy()
    d["cluster_sm"] = d["study_id"].astype(str) + "||" + d["measure"].astype(str)
    # Keep ONLY clusters that actually vary in dose
    dose_nuniq = d.groupby("cluster_sm")[dose_col].transform("nunique")
    d = d[dose_nuniq >= 2].copy()

    n = d["n"].astype(float)
    bc = 1.0 / (2.0 * (n - 1.0))
    d["y"] = np.log(d["post.sd"]) + bc
    d["x_mpost"] = np.log(d["post.mean"])
    d["x_spre"] = np.log(d["pre.sd"]) + bc
    d["x_mpre"] = np.log(d["pre.mean"])
    d["x_dose"] = d[dose_col].astype(float) / dose_scale
    d["w"] = 2.0 * (n - 1.0)

    cols = ["y", "x_mpost", "x_spre", "x_mpre", "x_dose"]
    for col in cols:
        wmean = d.groupby("cluster_sm").apply(lambda g: np.average(g[col], weights=g["w"]), include_groups=False)
        d[col + "_dm"] = d[col] - d["cluster_sm"].map(wmean)

    X = d[["x_mpost_dm", "x_spre_dm", "x_mpre_dm", "x_dose_dm"]].to_numpy(dtype=float)
    y = d["y_dm"].to_numpy(dtype=float)
    v = 1.0 / d["w"].to_numpy(dtype=float)
    clusters = d["study_id"].to_numpy()

    # Exact CR2 + Satterthwaite on the FE-demeaned WLS (working V_j = diag(v_j))
    uniq = np.unique(clusters)
    J = len(uniq)
    p = X.shape[1]
    blocks = [np.where(clusters == c)[0] for c in uniq]
    W_diag = 1.0 / v
    M = np.linalg.inv((X * W_diag[:, None]).T @ X)
    beta = M @ ((X * W_diag[:, None]).T @ y)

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
        df_s = float(max((np.trace(G) ** 2) / max(float(np.sum(G * G)), 1e-16), 1.0))
        t95 = float(stats.t.ppf(0.975, df=df_s))
        return {
            "est": est, "se": se, "df_satt": df_s,
            "ci_low": est - t95 * se, "ci_high": est + t95 * se,
            "p_value": float(2.0 * (1.0 - stats.t.cdf(abs(est / se), df=df_s))),
        }

    return {
        "k_arms": int(len(d)),
        "J_studies": int(J),
        "beta_ln_mean_post": cr2_param(0),
        "beta_ln_sd_pre": cr2_param(1),
        "beta_dose_per_unit": cr2_param(3),
        "dose_scale": dose_scale,
    }


def run_loso(df_c: pd.DataFrame, y_col: str, v_col: str, cov_col: str) -> dict[str, Any]:
    ests = []
    for st in df_c["study_id"].unique():
        sub = df_c[df_c["study_id"] != st]
        res = fit_clustered_meta(
            sub[y_col].to_numpy(), sub[v_col].to_numpy(), sub["study_id"].to_numpy(),
            shared_keys=sub["shared_ref_key"].to_numpy(), shared_cov=sub[cov_col].to_numpy(),
        )
        ests.append((st, str(df_c.loc[df_c["study_id"] == st, "study_label"].iloc[0]), res["est"]))
    df_l = pd.DataFrame(ests, columns=["study_id", "study_label", "est_without"])
    mn = df_l.loc[df_l["est_without"].idxmin()]
    mx = df_l.loc[df_l["est_without"].idxmax()]
    return {
        "min_est": float(mn["est_without"]), "min_dropped": str(mn["study_label"]),
        "max_est": float(mx["est_without"]), "max_dropped": str(mx["study_label"]),
    }


def fit_c(df_c: pd.DataFrame, y_col: str, v_col: str, cov_col: str | None = None, X: np.ndarray | None = None, param_index: int = 0, rho: float = 0.6) -> dict[str, Any]:
    sk = df_c["shared_ref_key"].to_numpy() if cov_col is not None else None
    sc = df_c[cov_col].to_numpy() if cov_col is not None else None
    return fit_clustered_meta(df_c[y_col].to_numpy(), df_c[v_col].to_numpy(), df_c["study_id"].to_numpy(), X=X, rho=rho, param_index=param_index, shared_keys=sk, shared_cov=sc)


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
            "pelland_duplicate_arm_rows": p_dups, "robinson_duplicate_arm_rows": r_dups,
            "pelland_control_rows": int(len(p_ctrl)),
            "equiv_bound_lnCVR": EQUIV_BOUND,
        },
        "primary": {"pelland": {}, "robinson": {}},
        "extreme_arm": {"pelland": {}, "robinson": {}},
        "delta_sd_direct": {},
        "implied_sd_ir_pct": {},
        "dose_regression": {},
        "protocol_sec5_arm_continuous": {},
        "hypotheses": {},
        "mean_variance_regression": {},
        "arm_buckets": {},
        "sensitivity": {"pelland": [], "robinson": []},
    }

    # 1. Primary (common-reference, exact shared-ref covariance) + Extreme-arm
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

    # Implied max SD_IR (% of baseline muscle size) at 95% CI upper bound
    summary["implied_sd_ir_pct"] = {
        "pelland_d_lnCVR_ci95_upper": implied_sd_ir_pct(p_cv_med, summary["primary"]["pelland"]["d_lnCVR"]["ci_high"]),
        "pelland_d_lnVR_ci95_upper": implied_sd_ir_pct(p_cv_med, summary["primary"]["pelland"]["d_lnVR"]["ci_high"]),
        "robinson_d_lnCVR_ci95_upper": implied_sd_ir_pct(r_cv_med, summary["primary"]["robinson"]["d_lnCVR"]["ci_high"]),
        "robinson_d_lnVR_ci95_upper": implied_sd_ir_pct(r_cv_med, summary["primary"]["robinson"]["d_lnVR"]["ci_high"]),
        "equiv_10pct_at_pelland_cv": implied_sd_ir_pct(p_cv_med, EQUIV_BOUND),
        "equiv_10pct_at_robinson_cv": implied_sd_ir_pct(r_cv_med, EQUIV_BOUND),
    }

    # Direct change-score SD ratio (lnVR_delta)
    p_dsd = p_c[p_c["lnVR_delta"].notna()]
    r_dsd = r_c[r_c["lnVR_delta"].notna()]
    summary["delta_sd_direct"]["pelland"] = fit_c(p_dsd, "lnVR_delta", "v_lnVR_delta", "cov_ref_lnVR_post")
    summary["delta_sd_direct"]["robinson"] = fit_c(r_dsd, "lnVR_delta", "v_lnVR_delta", "cov_ref_lnVR_post")

    # 2. Protocol §4.2 contrast-level dose-difference meta-regressions
    X_pd = np.column_stack([np.ones(len(p_c)), p_c["abs_delta_dose"].to_numpy() / 10.0])
    X_rd = np.column_stack([np.ones(len(r_c)), r_c["abs_delta_dose"].to_numpy() / 3.0])
    summary["dose_regression"]["pelland_d_lnCVR_per_10sets"] = fit_c(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_pd, param_index=1)
    summary["dose_regression"]["robinson_d_lnCVR_per_3rir"] = fit_c(r_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_rd, param_index=1)

    # 3. Protocol §5 continuous arm-level regressions (adjusted for weeks & train.status)
    X_pa = np.column_stack([
        np.ones(len(p_arm)),
        p_arm["sets.week.fractional"].to_numpy(dtype=float) / 10.0,
        p_arm["weeks"].to_numpy(dtype=float) / 10.0,
        (p_arm["train.status"].str.lower() == "trained").astype(float).to_numpy(),
    ])
    X_ra = np.column_stack([
        np.ones(len(r_arm)),
        -r_arm["avg.rir"].to_numpy(dtype=float) / 3.0,  # positive = closer to failure
        r_arm["weeks"].to_numpy(dtype=float) / 10.0,
        (r_arm["train.status"].str.lower() == "trained").astype(float).to_numpy(),
    ])
    summary["protocol_sec5_arm_continuous"]["pelland_lnCVR_per_10sets"] = fit_clustered_meta(
        p_arm["lnCVR_paired"].to_numpy(), p_arm["v_lnCVR_paired"].to_numpy(), p_arm["study_id"].to_numpy(), X=X_pa, param_index=1
    )
    summary["protocol_sec5_arm_continuous"]["pelland_lnVR_per_10sets"] = fit_clustered_meta(
        p_arm["lnVR_paired"].to_numpy(), p_arm["v_lnVR_paired"].to_numpy(), p_arm["study_id"].to_numpy(), X=X_pa, param_index=1
    )
    summary["protocol_sec5_arm_continuous"]["robinson_lnCVR_per_3rir"] = fit_clustered_meta(
        r_arm["lnCVR_paired"].to_numpy(), r_arm["v_lnCVR_paired"].to_numpy(), r_arm["study_id"].to_numpy(), X=X_ra, param_index=1
    )
    summary["protocol_sec5_arm_continuous"]["robinson_lnVR_per_3rir"] = fit_clustered_meta(
        r_arm["lnVR_paired"].to_numpy(), r_arm["v_lnVR_paired"].to_numpy(), r_arm["study_id"].to_numpy(), X=X_ra, param_index=1
    )

    # 4. Pre-specified domain hypotheses H1-H4 (all with CR2 + Satterthwaite)
    p_cross18 = p_c[(p_c["dose_high"] >= 18) & (p_c["dose_low"] < 18)]
    p_le15 = p_c[p_c["dose_high"] <= 15]
    summary["hypotheses"]["H1_volume_cross_18"] = fit_c(p_cross18, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    summary["hypotheses"]["H1_volume_within_le15"] = fit_c(p_le15, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    X_h1_diff = np.column_stack([np.ones(len(p_c)), ((p_c["dose_high"] >= 18) & (p_c["dose_low"] < 18)).astype(float).to_numpy()])
    summary["hypotheses"]["H1_volume_cross18_vs_rest"] = fit_c(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_h1_diff, param_index=1)
    s_c = (p_arm["sets.week.fractional"].to_numpy(dtype=float) - 12.0) / 10.0
    X_pq = np.column_stack([np.ones(len(p_arm)), s_c, s_c ** 2])
    summary["hypotheses"]["H1_arm_quad_term"] = fit_clustered_meta(
        p_arm["lnCVR_paired"].to_numpy(), p_arm["v_lnCVR_paired"].to_numpy(), p_arm["study_id"].to_numpy(), X=X_pq, param_index=2
    )

    r_fat = r_c[(r_c["dose_high"] <= 1.0) & (r_c["dose_low"] >= 2.0) & (r_c["dose_low"] <= 5.0)]
    r_fail = r_c[(r_c["dose_high"] == 0.0) & (r_c["dose_low"] > 0.0)]
    r_stim = r_c[(r_c["dose_high"] <= 5.0) & (r_c["dose_low"] > 5.0)]
    summary["hypotheses"]["H2_rir_fatigue_0_1_vs_2_5"] = fit_c(r_fat, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    summary["hypotheses"]["H2_rir_strict_0_vs_gt0"] = fit_c(r_fail, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    summary["hypotheses"]["H2_rir_stim_le5_vs_gt5"] = fit_c(r_stim, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    rir_c = (r_arm["avg.rir"].to_numpy(dtype=float) - 4.0) / 5.0
    X_rq = np.column_stack([np.ones(len(r_arm)), rir_c, rir_c ** 2])
    summary["hypotheses"]["H2_arm_quad_lnCVR"] = fit_clustered_meta(
        r_arm["lnCVR_paired"].to_numpy(), r_arm["v_lnCVR_paired"].to_numpy(), r_arm["study_id"].to_numpy(), X=X_rq, param_index=2
    )

    p_72 = p_c[p_c["swelling_safe_72h"]]
    p_lt72_known = p_c[(~p_c["swelling_safe_72h"]) & (~p_c["swelling_not_reported"])]
    p_nr = p_c[p_c["swelling_not_reported"]]
    summary["hypotheses"]["H3_pelland_ge72h"] = fit_c(p_72, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    summary["hypotheses"]["H3_pelland_lt72h_known"] = fit_c(p_lt72_known, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    summary["hypotheses"]["H3_pelland_not_reported"] = fit_c(p_nr, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
    X_swel = np.column_stack([np.ones(len(p_c)), p_c["swelling_safe_72h"].astype(float).to_numpy()])
    summary["hypotheses"]["H3_pelland_72h_vs_other"] = fit_c(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_swel, param_index=1)

    for ds_name, df_c, d_scale in [("pelland", p_c, 10.0), ("robinson", r_c, 3.0)]:
        tr = df_c[df_c["train_status"] == "trained"]
        un = df_c[df_c["train_status"] == "untrained"]
        summary["hypotheses"][f"H4_{ds_name}_trained"] = fit_c(tr, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
        summary["hypotheses"][f"H4_{ds_name}_untrained"] = fit_c(un, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")
        tr_ind = (df_c["train_status"] == "trained").astype(float).to_numpy()
        X_tr = np.column_stack([np.ones(len(df_c)), tr_ind])
        summary["hypotheses"][f"H4_{ds_name}_trained_minus_untrained"] = fit_c(df_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_tr, param_index=1)
        dd = df_c["abs_delta_dose"].to_numpy() / d_scale
        X_int = np.column_stack([np.ones(len(df_c)), dd, tr_ind, dd * tr_ind])
        summary["hypotheses"][f"H4_{ds_name}_dose_x_trained"] = fit_c(df_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", X=X_int, param_index=3)

    # 5. Fixed arm-based mean-variance regressions (dose-varying clusters only!)
    summary["mean_variance_regression"]["pelland_per_10sets"] = arm_mean_variance_regression(p_act, "sets.week.fractional", 10.0)
    summary["mean_variance_regression"]["robinson_per_3rir"] = arm_mean_variance_regression(r_act, "avg.rir", -3.0)

    # 6. Arm buckets for plots
    for label, mask in [
        ("<=5", p_arm["sets.week.fractional"] <= 5),
        ("6-15", (p_arm["sets.week.fractional"] > 5) & (p_arm["sets.week.fractional"] <= 15)),
        ("16-17", (p_arm["sets.week.fractional"] > 15) & (p_arm["sets.week.fractional"] < 18)),
        (">=18", p_arm["sets.week.fractional"] >= 18),
    ]:
        sub = p_arm[mask]
        summary["arm_buckets"].setdefault("pelland", []).append({
            "bucket": label,
            "lnRR": fit_clustered_meta(sub["lnRR_paired"].to_numpy(), sub["v_lnRR_paired"].to_numpy(), sub["study_id"].to_numpy()),
            "lnCVR": fit_clustered_meta(sub["lnCVR_paired"].to_numpy(), sub["v_lnCVR_paired"].to_numpy(), sub["study_id"].to_numpy()),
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
            "lnRR": fit_clustered_meta(sub["lnRR_paired"].to_numpy(), sub["v_lnRR_paired"].to_numpy(), sub["study_id"].to_numpy()),
            "lnCVR": fit_clustered_meta(sub["lnCVR_paired"].to_numpy(), sub["v_lnCVR_paired"].to_numpy(), sub["study_id"].to_numpy()),
        })

    # 7. Sensitivity / mini-multiverse (common-ref CR2)
    for label, sub in [
        ("Primary (Common-ref, r=emp)", p_c),
        ("Extreme-arm (zero shared arms)", p_ext),
        ("Between-subject only", p_c[p_c["design"] == "between"]),
        ("Whole-muscle imaging only", p_c[p_c["whole_muscle"]]),
        (">=72h post-session only", p_c[p_c["swelling_safe_72h"]]),
        ("Trained only", p_c[p_c["train_status"] == "trained"]),
        ("Untrained only", p_c[p_c["train_status"] == "untrained"]),
    ]:
        cc = None if "Extreme-arm" in label else "cov_ref_d_lnCVR"
        summary["sensitivity"]["pelland"].append({"spec": label, **fit_c(sub, "d_lnCVR", "v_d_lnCVR", cc)})

    for col, lbl in [("sets.week.direct", "Direct sets only"), ("sets.week.all", "Total (all) sets")]:
        c_alt, _ = build_common_ref_contrasts(p_act[p_act[col] > 0], col, True, "design")
        summary["sensitivity"]["pelland"].append({"spec": lbl, **fit_c(c_alt, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")})
    c_rowr, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design", r_col="ri_row_wins")
    summary["sensitivity"]["pelland"].append({"spec": "Row-specific r (Winsorized)", **fit_c(c_rowr, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")})
    for r_val in [0.50, 0.70, 0.85, 0.95]:
        c_r, _ = build_common_ref_contrasts(p_act, "sets.week.fractional", True, "design", r_override=r_val)
        summary["sensitivity"]["pelland"].append({"spec": f"r = {r_val:.2f}", **fit_c(c_r, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")})

    for label, sub in [
        ("Primary (Common-ref, r=emp)", r_c),
        ("Extreme-arm (zero shared arms)", r_ext),
        ("Between-subject only", r_c[r_c["design"] == "between"]),
        ("Whole-muscle imaging only", r_c[r_c["whole_muscle"]]),
        ("Set-equated only", r_c[r_c["set_rep_equated"] == "set"]),
        ("Rep-equated only", r_c[r_c["set_rep_equated"] == "rep"]),
        ("Trained only", r_c[r_c["train_status"] == "trained"]),
        ("Untrained only", r_c[r_c["train_status"] == "untrained"]),
    ]:
        cc = None if "Extreme-arm" in label else "cov_ref_d_lnCVR"
        summary["sensitivity"]["robinson"].append({"spec": label, **fit_c(sub, "d_lnCVR", "v_d_lnCVR", cc)})

    c_rrow, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design", r_col="ri_row_wins")
    summary["sensitivity"]["robinson"].append({"spec": "Row-specific r (Winsorized)", **fit_c(c_rrow, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")})
    for r_val in [0.50, 0.70, 0.85, 0.95]:
        c_r, _ = build_common_ref_contrasts(r_act, "avg.rir", False, "within.between.design", r_override=r_val)
        summary["sensitivity"]["robinson"].append({"spec": f"r = {r_val:.2f}", **fit_c(c_r, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")})

    summary["loso"] = {
        "pelland_d_lnCVR": run_loso(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR"),
        "robinson_d_lnCVR": run_loso(r_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR"),
    }

    pd.DataFrame(summary["sensitivity"]["pelland"]).to_csv(TABLES_DIR / "sensitivity_pelland.csv", index=False)
    pd.DataFrame(summary["sensitivity"]["robinson"]).to_csv(TABLES_DIR / "sensitivity_robinson.csv", index=False)
    with open(SUMMARY_JSON, "w") as f:
        json.dump(summary, f, indent=2)

    print("=== REVISION 2 ANALYSIS COMPLETE (CR2 + SATTERTHWAITE) ===")
    print(f"Empirical r: Pelland={p_r_emp:.3f} (med CV_pre={p_cv_med:.3f}), Robinson={r_r_emp:.3f} (med CV_pre={r_cv_med:.3f})")
    for ds in ["pelland", "robinson"]:
        print(f"\n--- PRIMARY COMMON-REF CONTRASTS: {ds.upper()} ---")
        for m, r in summary["primary"][ds].items():
            print(
                f"  {m:10s}: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}] (df={r['df_satt']:.1f}, p={r['p_value']:.4f}) "
                f"| tau={r['tau_total']:.3f}, I2={r['I2_total']:.1f}%, PI=[{r['pi_low']:+.3f},{r['pi_high']:+.3f}] (J={r['J']}, k={r['k']})"
            )
    print("\n--- IMPLIED MAX SD_IR (% baseline size) AT 95% CI UPPER BOUND ---")
    for k, v in summary["implied_sd_ir_pct"].items():
        print(f"  {k:32s}: {v:.2f}%")
    print("\n--- DIRECT CHANGE-SCORE SD RATIO (lnVR_delta) ---")
    for ds, r in summary["delta_sd_direct"].items():
        print(f"  {ds:10s}: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}] (df={r['df_satt']:.1f}, p={r['p_value']:.4f}, J={r['J']}, k={r['k']})")
    print("\n--- H1-H4 HYPOTHESES (CR2 + SATTERTHWAITE) ---")
    for kh, r in summary["hypotheses"].items():
        print(f"  {kh:36s}: {r['est']:+.4f} [{r['ci_low']:+.4f}, {r['ci_high']:+.4f}] (df={r['df_satt']:.1f}, p={r['p_value']:.4f}, J={r['J']}, k={r['k']})")
    print("\n--- MEAN-VARIANCE REGRESSION (DOSE-VARYING ONLY, CR2) ---")
    for km, mv in summary["mean_variance_regression"].items():
        bm, bd = mv["beta_ln_mean_post"], mv["beta_dose_per_unit"]
        print(f"  {km:20s}: beta_lnMean={bm['est']:+.3f} [{bm['ci_low']:+.3f},{bm['ci_high']:+.3f}] (df={bm['df_satt']:.1f}) | beta_dose={bd['est']:+.4f} [{bd['ci_low']:+.4f},{bd['ci_high']:+.4f}] (df={bd['df_satt']:.1f}, p={bd['p_value']:.4f}, J={mv['J_studies']})")


if __name__ == "__main__":
    main()
