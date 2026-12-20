"""Automated mathematical verification and independent R (metafor + clubSandwich) cross-check suite."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_analysis import (
    build_common_ref_contrasts,
    build_sampling_blocks,
    fit_clustered_meta,
    implied_excess_sd_ir_pct,
)

ROOT = Path(__file__).resolve().parent.parent


def make_two_arm_df(
    n1: int, m1_pre: float, s1_pre: float, m1_post: float, s1_post: float,
    n2: int, m2_pre: float, s2_pre: float, m2_post: float, s2_post: float,
    r: float = 0.85, design: str = "between",
) -> pd.DataFrame:
    return pd.DataFrame([
        {
            "study_id": "S1", "study_label": "Test 2026", "measure": "VL_MT", "outcome_dim": "1D_thickness",
            "group": 1, "design": design, "train.status": "trained", "whole_muscle": True,
            "swelling_safe_72h": True, "swelling_not_reported": False, "weeks": 10.0,
            "dose": 20.0, "n": n1, "pre.mean": m1_pre, "pre.sd": s1_pre,
            "post.mean": m1_post, "post.sd": s1_post, "ri_emp": r, "delta_sd_rec": 1.2,
        },
        {
            "study_id": "S1", "study_label": "Test 2026", "measure": "VL_MT", "outcome_dim": "1D_thickness",
            "group": 2, "design": design, "train.status": "trained", "whole_muscle": True,
            "swelling_safe_72h": True, "swelling_not_reported": False, "weeks": 10.0,
            "dose": 10.0, "n": n2, "pre.mean": m2_pre, "pre.sd": s2_pre,
            "post.mean": m2_post, "post.sd": s2_post, "ri_emp": r, "delta_sd_rec": 1.0,
        },
    ])


def test_textbook_and_unilateral_rescaling() -> None:
    df = make_two_arm_df(15, 20.0, 4.0, 22.0, 4.8, 12, 20.0, 4.0, 21.0, 4.2, r=0.90, design="within")
    c0, _ = build_common_ref_contrasts(df, "dose", True, "design", r_override=0.90, r_limb=0.0)
    c7, _ = build_common_ref_contrasts(df, "dose", True, "design", r_override=0.90, r_limb=0.70)
    # cov_ref_d_lnVR must scale identically with v_d_lnVR (no clamp artifact!)
    ratio_v = c7["v_d_lnVR"].iloc[0] / c0["v_d_lnVR"].iloc[0]
    ratio_cov = c7["cov_ref_d_lnVR"].iloc[0] / c0["cov_ref_d_lnVR"].iloc[0]
    assert np.isclose(ratio_v, 1.0 - 0.70 ** 2, atol=1e-12)
    assert np.isclose(ratio_cov, 1.0 - 0.70 ** 2, atol=1e-12)
    assert c7["cov_ref_d_lnCVR"].iloc[0] < c7["v_d_lnCVR"].iloc[0]
    print("[PASS] test_textbook_and_unilateral_rescaling")


def test_cr2_and_satterthwaite_df() -> None:
    J = 12
    y = np.linspace(-0.05, 0.07, J)
    v = np.full(J, 0.04)
    res = fit_clustered_meta(y, v, np.arange(J))
    assert np.isclose(res["df_satt"], J - 1, atol=1e-8)

    J1, J2 = 6, 14
    rng = np.random.default_rng(7)
    y2 = rng.normal(0.0, 0.1, J1 + J2)
    v2 = np.full(J1 + J2, 0.02)
    X2 = np.column_stack([np.ones(J1 + J2), np.r_[np.ones(J1), np.zeros(J2)]])
    res2 = fit_clustered_meta(y2, v2, np.arange(J1 + J2), X=X2, param_index=1)
    exp_ws = (1 / J1 + 1 / J2) ** 2 / ((1 / J1) ** 2 / (J1 - 1) + (1 / J2) ** 2 / (J2 - 1))
    assert np.isclose(res2["df_satt"], exp_ws, atol=0.05)
    print(f"[PASS] test_cr2_and_satterthwaite_df (balanced={res['df_satt']:.2f}, binary={res2['df_satt']:.2f} vs {exp_ws:.2f})")


def test_excess_sd_ir() -> None:
    val = implied_excess_sd_ir_pct(0.18, np.log(np.sqrt(0.18 ** 2 + 0.05 ** 2) / 0.18))
    assert np.isclose(val, 5.0, atol=1e-10)
    print("[PASS] test_excess_sd_ir")


def test_python_vs_r_crosscheck() -> None:
    with open(ROOT / "results/summary.json") as f:
        py = json.load(f)
    with open(ROOT / "results/additional_checks.json") as f:
        add = json.load(f)
    with open(ROOT / "results/r_crosscheck.json") as f:
        rr = json.load(f)

    max_est_diff, max_se_diff, max_df_diff = 0.0, 0.0, 0.0
    for ds in ["pelland", "robinson"]:
        for m in ["lnVR_post", "lnCVR_post", "d_lnVR", "d_lnCVR", "d_lnRR"]:
            p_res = py["primary"][ds][m]
            r_res = rr["primary"][ds][m]
            ed = abs(p_res["est"] - r_res["est"])
            sd = abs(p_res["se"] - r_res["se"])
            dd = abs(p_res["df_satt"] - r_res["df_satt"])
            max_est_diff = max(max_est_diff, ed)
            max_se_diff = max(max_se_diff, sd)
            max_df_diff = max(max_df_diff, dd)
            assert ed < 0.002, f"Mismatch est {ds} {m}: py={p_res['est']} vs R={r_res['est']}"
            assert sd < 0.002, f"Mismatch se {ds} {m}: py={p_res['se']} vs R={r_res['se']}"
            assert dd < 0.25, f"Mismatch df {ds} {m}: py={p_res['df_satt']} vs R={r_res['df_satt']}"

    extra_pairs = [
        ("pelland_log2_dose_d_lnVR", py["dose_origin_regression"]["pelland_d_lnVR_per_doubling"]),
        ("pelland_log2_dose_d_lnCVR", py["dose_origin_regression"]["pelland_d_lnCVR_per_doubling"]),
        ("robinson_h2_direct_d_lnCVR", py["hypotheses"]["H2_rir_fatigue_direct_0_1_vs_2_5"]),
        ("robinson_n_ge_12_d_lnVR", add["large_trial_subsets"]["robinson_n_ge_12_d_lnVR"]),
        ("robinson_n_ge_12_d_lnCVR", add["large_trial_subsets"]["robinson_n_ge_12_d_lnCVR"]),
    ]
    for name, p_res in extra_pairs:
        r_res = rr["additional"][name]
        ed = abs(p_res["est"] - r_res["est"])
        sd = abs(p_res["se"] - r_res["se"])
        dd = abs(p_res["df_satt"] - r_res["df_satt"])
        max_est_diff = max(max_est_diff, ed)
        max_se_diff = max(max_se_diff, sd)
        max_df_diff = max(max_df_diff, dd)
        assert ed < 0.002, f"Mismatch est {name}: py={p_res['est']} vs R={r_res['est']}"
        assert sd < 0.002, f"Mismatch se {name}: py={p_res['se']} vs R={r_res['se']}"
        assert dd < 0.25, f"Mismatch df {name}: py={p_res['df_satt']} vs R={r_res['df_satt']}"

    for km in ["pelland_per_10sets", "robinson_per_3rir"]:
        for pk in ["beta_ln_mean_post", "beta_dose_per_unit"]:
            p_res = py["mean_variance_regression"][km][pk]
            r_res = rr["mean_variance_regression"][km][pk]
            assert abs(p_res["est"] - r_res["est"]) < 1e-4, f"FE est mismatch {km} {pk}: py={p_res['est']} vs R={r_res['est']}"
            assert abs(p_res["se"] - r_res["se"]) < 0.005, f"FE se mismatch {km} {pk}: py={p_res['se']} vs R={r_res['se']}"
            assert abs(p_res["df_satt"] - r_res["df_satt"]) < 0.1, f"FE df mismatch {km} {pk}: py={p_res['df_satt']} vs R={r_res['df_satt']}"
            assert abs(p_res["p_value"] - r_res["p_value"]) < 0.002, f"FE p mismatch {km} {pk}: py={p_res['p_value']} vs R={r_res['p_value']}"

    assert py["meta"]["study_overlap_count"] == 0, "Expected 0 study overlap"
    print(
        f"[PASS] test_python_vs_r_crosscheck (15 REML+CR2 models + 4 FE-CR2 params match metafor+clubSandwich! "
        f"max |Δest|={max_est_diff:.2e}, |Δse|={max_se_diff:.2e}, |Δdf|={max_df_diff:.3f})"
    )


def main() -> None:
    test_textbook_and_unilateral_rescaling()
    test_cr2_and_satterthwaite_df()
    test_excess_sd_ir()
    test_python_vs_r_crosscheck()
    print("\nALL VERIFICATION & R CROSS-CHECK TESTS PASSED (4/4).")


if __name__ == "__main__":
    main()
