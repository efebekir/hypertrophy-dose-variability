"""Automated mathematical verification suite for scripts/run_analysis.py and saved outputs."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_analysis import build_contrasts, fit_clustered_meta

ROOT = Path(__file__).resolve().parent.parent


def make_two_arm_df(
    n1: int, m1_pre: float, s1_pre: float, m1_post: float, s1_post: float,
    n2: int, m2_pre: float, s2_pre: float, m2_post: float, s2_post: float,
    r: float = 0.85,
) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "study_id": "S1", "study_label": "Test 2026", "measure": "VL_MT", "group": 1,
                "design": "between", "train.status": "trained", "whole_muscle": True,
                "swelling_safe_72h": True, "weeks": 10.0, "dose": 20.0, "n": n1,
                "pre.mean": m1_pre, "pre.sd": s1_pre, "post.mean": m1_post, "post.sd": s1_post, "ri_emp": r,
            },
            {
                "study_id": "S1", "study_label": "Test 2026", "measure": "VL_MT", "group": 2,
                "design": "between", "train.status": "trained", "whole_muscle": True,
                "swelling_safe_72h": True, "weeks": 10.0, "dose": 10.0, "n": n2,
                "pre.mean": m2_pre, "pre.sd": s2_pre, "post.mean": m2_post, "post.sd": s2_post, "ri_emp": r,
            },
        ]
    )


def test_textbook_formulas() -> None:
    n1, m1_pre, s1_pre, m1_post, s1_post = 15, 20.0, 4.0, 22.0, 4.8
    n2, m2_pre, s2_pre, m2_post, s2_post = 12, 20.0, 4.0, 21.0, 4.2
    for r in [0.0, 0.5, 0.9]:
        df = make_two_arm_df(n1, m1_pre, s1_pre, m1_post, s1_post, n2, m2_pre, s2_pre, m2_post, s2_post, r=r)
        c, dups = build_contrasts(df, "dose", True, "design", r_override=r)
        assert dups == 0 and len(c) == 1
        row = c.iloc[0]

        bc = 1.0 / (2 * (n1 - 1)) - 1.0 / (2 * (n2 - 1))
        exp_lnVR_post = np.log(s1_post / s2_post) + bc
        exp_v_lnVR_post = 1.0 / (2 * (n1 - 1)) + 1.0 / (2 * (n2 - 1))
        cv1_pre, cv1_post = s1_pre / m1_pre, s1_post / m1_post
        cv2_pre, cv2_post = s2_pre / m2_pre, s2_post / m2_post
        exp_lnCVR_post = np.log(cv1_post / cv2_post) + bc
        exp_v_lnCVR_post = cv1_post ** 2 / n1 + 1.0 / (2 * (n1 - 1)) + cv2_post ** 2 / n2 + 1.0 / (2 * (n2 - 1))
        exp_d_lnVR = np.log(s1_post / s1_pre) - np.log(s2_post / s2_pre)
        exp_v_d_lnVR = (1 - r ** 2) / (n1 - 1) + (1 - r ** 2) / (n2 - 1)
        exp_d_lnCVR = np.log(cv1_post / cv1_pre) - np.log(cv2_post / cv2_pre)
        exp_v_d_lnCVR = (
            (cv1_pre ** 2 + cv1_post ** 2 - 2 * r * cv1_pre * cv1_post) / n1 + (1 - r ** 2) / (n1 - 1)
            + (cv2_pre ** 2 + cv2_post ** 2 - 2 * r * cv2_pre * cv2_post) / n2 + (1 - r ** 2) / (n2 - 1)
        )

        assert np.isclose(row["lnVR_post"], exp_lnVR_post, atol=1e-12)
        assert np.isclose(row["v_lnVR_post"], exp_v_lnVR_post, atol=1e-12)
        assert np.isclose(row["lnCVR_post"], exp_lnCVR_post, atol=1e-12)
        assert np.isclose(row["v_lnCVR_post"], exp_v_lnCVR_post, atol=1e-12)
        assert np.isclose(row["d_lnVR"], exp_d_lnVR, atol=1e-12)
        assert np.isclose(row["v_d_lnVR"], exp_v_d_lnVR, atol=1e-12)
        assert np.isclose(row["d_lnCVR"], exp_d_lnCVR, atol=1e-12)
        assert np.isclose(row["v_d_lnCVR"], exp_v_d_lnCVR, atol=1e-12)
    print("[PASS] test_textbook_formulas (r = 0.0, 0.5, 0.9)")


def test_antisymmetry_and_scale_invariance() -> None:
    df = make_two_arm_df(16, 25.0, 3.5, 28.0, 4.1, 11, 24.0, 3.8, 25.5, 3.9, r=0.88)
    c1, _ = build_contrasts(df, "dose", True, "design")
    c2, _ = build_contrasts(df, "dose", False, "design")  # flips high/low role
    for col in ["lnVR_post", "lnCVR_post", "d_lnVR", "d_lnCVR", "d_lnRR"]:
        assert np.isclose(c1[col].iloc[0], -c2[col].iloc[0], atol=1e-12), f"Antisymmetry failed for {col}"
    for vcol in ["v_lnVR_post", "v_lnCVR_post", "v_d_lnVR", "v_d_lnCVR", "v_d_lnRR"]:
        assert np.isclose(c1[vcol].iloc[0], c2[vcol].iloc[0], atol=1e-12), f"Variance symmetry failed for {vcol}"

    # Unit scale invariance (e.g., cm -> mm, multiply all means & SDs by 10)
    df_mm = df.copy()
    for col in ["pre.mean", "pre.sd", "post.mean", "post.sd"]:
        df_mm[col] = df_mm[col] * 10.0
    c_mm, _ = build_contrasts(df_mm, "dose", True, "design")
    for col in ["lnVR_post", "lnCVR_post", "d_lnVR", "d_lnCVR", "d_lnRR", "v_lnVR_post", "v_lnCVR_post", "v_d_lnVR", "v_d_lnCVR", "v_d_lnRR"]:
        assert np.isclose(c1[col].iloc[0], c_mm[col].iloc[0], atol=1e-12), f"Scale invariance failed for {col}"
    print("[PASS] test_antisymmetry_and_scale_invariance")


def test_reml_solver() -> None:
    # 1. Zero heterogeneity check
    y = np.array([0.10, 0.12, 0.08, 0.11, 0.09, 0.10, 0.13, 0.07])
    v = np.full(len(y), 0.04)
    cl = np.arange(len(y))
    res = fit_clustered_meta(y, v, cl)
    assert np.isclose(res["est"], np.mean(y), atol=1e-6)
    assert res["tau2_study"] + res["tau2_within"] < 1e-4

    # 2. Synthetic heterogeneous clustered dataset (J = 40, tau_study = 0.25)
    rng = np.random.default_rng(42)
    J = 40
    mu_true, tau_true = 0.05, 0.25
    ys, vs, cls = [], [], []
    for j in range(J):
        u_j = rng.normal(0.0, tau_true)
        for _ in range(3):
            vi = 0.01
            ys.append(mu_true + u_j + rng.normal(0.0, np.sqrt(vi)))
            vs.append(vi)
            cls.append(j)
    res2 = fit_clustered_meta(np.array(ys), np.array(vs), np.array(cls), rho=0.0)
    assert res2["ci_low"] <= mu_true <= res2["ci_high"], "95% CI missed true intercept"
    assert 0.02 < res2["tau2_study"] < 0.15, f"Unexpected tau2_study={res2['tau2_study']}"
    print("[PASS] test_reml_solver (zero-het & synthetic J=40 recovery)")


def test_real_outputs() -> None:
    with open(ROOT / "results/summary.json") as f:
        s = json.load(f)
    with open(ROOT / "results/reviewer_checks.json") as f:
        rc = json.load(f)
    p_c = pd.read_csv(ROOT / "results/tables/pelland_contrasts.csv")
    r_c = pd.read_csv(ROOT / "results/tables/robinson_contrasts.csv")

    assert len(p_c) == 88 and p_c["study_id"].nunique() == 20
    assert len(r_c) == 100 and r_c["study_id"].nunique() == 26
    assert (p_c["dose_high"] > p_c["dose_low"]).all()
    assert (r_c["dose_high"] < r_c["dose_low"]).all()

    for ds in ["pelland", "robinson"]:
        for m, vals in s["primary"][ds].items():
            assert np.isfinite(vals["est"]) and np.isfinite(vals["ci_low"]) and np.isfinite(vals["ci_high"])
        for m, vals in rc["extreme_arm"][ds].items():
            assert np.isfinite(vals["est"]) and np.isfinite(vals["ci_low"]) and np.isfinite(vals["ci_high"])
    print("[PASS] test_real_outputs (counts, dose ordering, zero NaNs)")


def main() -> None:
    test_textbook_formulas()
    test_antisymmetry_and_scale_invariance()
    test_reml_solver()
    test_real_outputs()
    print("\nALL VERIFICATION TESTS PASSED (4/4).")


if __name__ == "__main__":
    main()
