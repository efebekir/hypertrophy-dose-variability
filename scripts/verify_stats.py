"""Revision 2: Automated mathematical verification suite (CR2, Satterthwaite df, shared-ref cov, SD_IR, outputs)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_analysis import (
    build_common_ref_contrasts,
    build_sampling_blocks,
    fit_clustered_meta,
    implied_sd_ir_pct,
)

ROOT = Path(__file__).resolve().parent.parent


def make_two_arm_df(
    n1: int, m1_pre: float, s1_pre: float, m1_post: float, s1_post: float,
    n2: int, m2_pre: float, s2_pre: float, m2_post: float, s2_post: float,
    r: float = 0.85,
) -> pd.DataFrame:
    return pd.DataFrame([
        {
            "study_id": "S1", "study_label": "Test 2026", "measure": "VL_MT", "group": 1,
            "design": "between", "train.status": "trained", "whole_muscle": True,
            "swelling_safe_72h": True, "swelling_not_reported": False, "weeks": 10.0,
            "dose": 20.0, "n": n1, "pre.mean": m1_pre, "pre.sd": s1_pre,
            "post.mean": m1_post, "post.sd": s1_post, "ri_emp": r, "delta_sd_rec": 1.2,
        },
        {
            "study_id": "S1", "study_label": "Test 2026", "measure": "VL_MT", "group": 2,
            "design": "between", "train.status": "trained", "whole_muscle": True,
            "swelling_safe_72h": True, "swelling_not_reported": False, "weeks": 10.0,
            "dose": 10.0, "n": n2, "pre.mean": m2_pre, "pre.sd": s2_pre,
            "post.mean": m2_post, "post.sd": s2_post, "ri_emp": r, "delta_sd_rec": 1.0,
        },
    ])


def test_textbook_formulas() -> None:
    n1, m1_pre, s1_pre, m1_post, s1_post = 15, 20.0, 4.0, 22.0, 4.8
    n2, m2_pre, s2_pre, m2_post, s2_post = 12, 20.0, 4.0, 21.0, 4.2
    for r in [0.0, 0.5, 0.9]:
        df = make_two_arm_df(n1, m1_pre, s1_pre, m1_post, s1_post, n2, m2_pre, s2_pre, m2_post, s2_post, r=r)
        c, dups = build_common_ref_contrasts(df, "dose", True, "design", r_override=r)
        assert dups == 0 and len(c) == 1
        row = c.iloc[0]
        bc = 1.0 / (2 * (n1 - 1)) - 1.0 / (2 * (n2 - 1))
        cv1_pre, cv1_post = s1_pre / m1_pre, s1_post / m1_post
        cv2_pre, cv2_post = s2_pre / m2_pre, s2_post / m2_post
        assert np.isclose(row["lnVR_post"], np.log(s1_post / s2_post) + bc, atol=1e-12)
        assert np.isclose(row["lnCVR_post"], np.log(cv1_post / cv2_post) + bc, atol=1e-12)
        assert np.isclose(row["d_lnVR"], np.log(s1_post / s1_pre) - np.log(s2_post / s2_pre), atol=1e-12)
        assert np.isclose(row["v_d_lnVR"], (1 - r ** 2) / (n1 - 1) + (1 - r ** 2) / (n2 - 1), atol=1e-12)
        assert np.isclose(row["d_lnCVR"], np.log(cv1_post / cv1_pre) - np.log(cv2_post / cv2_pre), atol=1e-12)
    print("[PASS] test_textbook_formulas")


def test_antisymmetry_and_scale_invariance() -> None:
    df = make_two_arm_df(16, 25.0, 3.5, 28.0, 4.1, 11, 24.0, 3.8, 25.5, 3.9, r=0.88)
    c1, _ = build_common_ref_contrasts(df, "dose", True, "design")
    c2, _ = build_common_ref_contrasts(df, "dose", False, "design")
    for col in ["lnVR_post", "lnCVR_post", "d_lnVR", "d_lnCVR", "d_lnRR"]:
        assert np.isclose(c1[col].iloc[0], -c2[col].iloc[0], atol=1e-12)
    df_mm = df.copy()
    for col in ["pre.mean", "pre.sd", "post.mean", "post.sd", "delta_sd_rec"]:
        df_mm[col] = df_mm[col] * 10.0
    c_mm, _ = build_common_ref_contrasts(df_mm, "dose", True, "design")
    for col in ["lnVR_post", "lnCVR_post", "d_lnVR", "d_lnCVR", "d_lnRR", "v_d_lnCVR"]:
        assert np.isclose(c1[col].iloc[0], c_mm[col].iloc[0], atol=1e-12)
    print("[PASS] test_antisymmetry_and_scale_invariance")


def test_cr2_and_satterthwaite_df() -> None:
    # 1. Balanced intercept-only: J identical 1-row studies -> df_satt MUST equal J - 1 exactly!
    J = 12
    y = np.linspace(-0.05, 0.07, J)
    v = np.full(J, 0.04)
    cl = np.arange(J)
    res = fit_clustered_meta(y, v, cl)
    assert np.isclose(res["df_satt"], J - 1, atol=1e-8), f"Expected df={J-1}, got {res['df_satt']}"
    assert np.isclose(res["est"], np.mean(y), atol=1e-6)

    # 2. Unbalanced binary moderator (J1=6 vs J2=14, equal unit variance): Satterthwaite df must be < J - 2
    J1, J2 = 6, 14
    rng = np.random.default_rng(7)
    y2 = rng.normal(0.0, 0.1, J1 + J2)
    v2 = np.full(J1 + J2, 0.02)
    cl2 = np.arange(J1 + J2)
    X2 = np.column_stack([np.ones(J1 + J2), np.r_[np.ones(J1), np.zeros(J2)]])
    res2 = fit_clustered_meta(y2, v2, cl2, X=X2, param_index=1)
    assert res2["df_satt"] < (J1 + J2 - 2), f"Expected Satterthwaite df < {J1+J2-2}, got {res2['df_satt']}"
    # Exact Welch-Satterthwaite df for two equal-variance groups of size J1=6, J2=14 is (1/6 + 1/14)^2 / ((1/6)^2/5 + (1/14)^2/13) = 9.52
    exp_ws = (1 / J1 + 1 / J2) ** 2 / ((1 / J1) ** 2 / (J1 - 1) + (1 / J2) ** 2 / (J2 - 1))
    assert np.isclose(res2["df_satt"], exp_ws, atol=0.05), f"Expected Welch-Satt ~{exp_ws:.2f}, got {res2['df_satt']:.2f}"
    print(f"[PASS] test_cr2_and_satterthwaite_df (balanced df={res['df_satt']:.2f}, binary Welch-Satt={res2['df_satt']:.2f} vs {exp_ws:.2f})")


def test_shared_ref_cov_and_sd_ir() -> None:
    v = np.array([0.04, 0.05, 0.06])
    cl = np.array(["S1", "S1", "S1"])
    sk = np.array(["S1||VL||1", "S1||VL||1", "S1||RF||1"])
    sc = np.array([0.02, 0.02, 0.03])
    _, S_blocks = build_sampling_blocks(v, cl, rho=0.6, shared_keys=sk, shared_cov=sc)
    S = S_blocks[0]
    assert np.isclose(S[0, 1], 0.02, atol=1e-12)
    assert np.isclose(S[0, 2], 0.6 * np.sqrt(0.04 * 0.06), atol=1e-12)
    assert np.all(np.linalg.eigvalsh(S) > 0)

    # Implied SD_IR check: CV_pre=0.18, U=0.03708 -> ~5.0%
    sd_ir = implied_sd_ir_pct(0.18, np.log(np.sqrt(0.18 ** 2 + 0.05 ** 2) / 0.18))
    assert np.isclose(sd_ir, 5.0, atol=1e-10)
    print("[PASS] test_shared_ref_cov_and_sd_ir")


def test_real_outputs() -> None:
    with open(ROOT / "results/summary.json") as f:
        s = json.load(f)
    with open(ROOT / "results/reviewer_checks.json") as f:
        rc = json.load(f)
    p_c = pd.read_csv(ROOT / "results/tables/pelland_contrasts.csv")
    r_c = pd.read_csv(ROOT / "results/tables/robinson_contrasts.csv")
    assert p_c["study_id"].nunique() == 20 and r_c["study_id"].nunique() == 26
    assert (p_c["dose_high"] > p_c["dose_low"]).all()
    assert (r_c["dose_high"] < r_c["dose_low"]).all()
    for ds in ["pelland", "robinson"]:
        for m, vals in s["primary"][ds].items():
            assert vals["converged"] is True
            assert np.isfinite(vals["est"]) and np.isfinite(vals["df_satt"]) and np.isfinite(vals["pi_low"])
    assert np.isfinite(rc["egger_uncoupled"]["pelland"]["p_value"])
    assert np.isfinite(rc["egger_uncoupled"]["robinson"]["p_value"])
    print("[PASS] test_real_outputs (converged, finite CR2/Satt/PIs, dose ordering)")


def main() -> None:
    test_textbook_formulas()
    test_antisymmetry_and_scale_invariance()
    test_cr2_and_satterthwaite_df()
    test_shared_ref_cov_and_sd_ir()
    test_real_outputs()
    print("\nALL REVISION 2 VERIFICATION TESTS PASSED (5/5).")


if __name__ == "__main__":
    main()
