"""Unit tests and Python-vs-R cross-check verification."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_analysis import (
    build_common_ref_contrasts,
    build_sampling_blocks,
    classify_outcome_dim,
    fit_clustered_meta,
    implied_excess_sd_ir_pct,
    load_pelland,
    load_robinson,
    min_sampling_eigenvalue,
)

ROOT = Path(__file__).resolve().parent.parent


def make_two_arm_df(
    n1: int, m1_pre: float, s1_pre: float, m1_post: float, s1_post: float,
    n2: int, m2_pre: float, s2_pre: float, m2_post: float, s2_post: float,
    r: float = 0.85, design: str = "between", is_paired: bool = False,
) -> pd.DataFrame:
    return pd.DataFrame([
        {
            "study_id": "S1", "raw_study_id": "S1", "lab_id": "L1", "study_label": "Test 2026",
            "measure": "VL_MT", "stratum_id": "all", "arm_uid": "S1||all||1",
            "outcome_dim": "1D_thickness", "group": 1, "design": design,
            "is_paired_study": is_paired, "train.status": "trained", "whole_muscle": True,
            "swelling_safe_72h": True, "swelling_not_reported": False, "weeks": 10.0,
            "dose": 20.0, "n": n1, "pre.mean": m1_pre, "pre.sd": s1_pre,
            "post.mean": m1_post, "post.sd": s1_post, "ri_emp": r, "delta_sd_rec": 1.2,
        },
        {
            "study_id": "S1", "raw_study_id": "S1", "lab_id": "L1", "study_label": "Test 2026",
            "measure": "VL_MT", "stratum_id": "all", "arm_uid": "S1||all||2",
            "outcome_dim": "1D_thickness", "group": 2, "design": design,
            "is_paired_study": is_paired, "train.status": "trained", "whole_muscle": True,
            "swelling_safe_72h": True, "swelling_not_reported": False, "weeks": 10.0,
            "dose": 10.0, "n": n2, "pre.mean": m2_pre, "pre.sd": s2_pre,
            "post.mean": m2_post, "post.sd": s2_post, "ri_emp": r, "delta_sd_rec": 1.0,
        },
    ])


def test_textbook_and_unilateral_rescaling() -> None:
    # Verified paired contralateral arms (equal n, is_paired_study=True) DO scale with exact cross-limb term
    df_p = make_two_arm_df(12, 20.0, 4.0, 22.0, 4.8, 12, 20.0, 4.0, 21.0, 4.2, r=0.90, design="within", is_paired=True)
    c0, _ = build_common_ref_contrasts(df_p, "dose", True, "design", r_override=0.90, r_limb=0.0)
    c7, _ = build_common_ref_contrasts(df_p, "dose", True, "design", r_override=0.90, r_limb=0.70)
    assert np.isclose(c7["v_d_lnVR"].iloc[0] / c0["v_d_lnVR"].iloc[0], 1.0 - 0.70 ** 2, atol=1e-12)
    assert np.isclose(c7["v_lo_d_lnVR"].iloc[0] / c0["v_lo_d_lnVR"].iloc[0], 1.0 - 0.70 ** 2, atol=1e-12)

    # Exact cross-limb mean term: CV1^2/n + CV2^2/n - 2*r_limb*CV1*CV2/n
    cv1, cv2 = 4.8 / 22.0, 4.2 / 21.0
    exp_m_post = (cv1 ** 2 + cv2 ** 2 - 2.0 * 0.70 * cv1 * cv2) / 12.0
    got_m_post = c7["v_lnCVR_post"].iloc[0] - c7["v_lnVR_post"].iloc[0]
    assert np.isclose(got_m_post, exp_m_post, atol=1e-12)

    # Unpaired / unequal-n arms MUST NOT scale with r_limb even if design='within'
    df_u = make_two_arm_df(15, 20.0, 4.0, 22.0, 4.8, 12, 20.0, 4.0, 21.0, 4.2, r=0.90, design="within", is_paired=False)
    u0, _ = build_common_ref_contrasts(df_u, "dose", True, "design", r_override=0.90, r_limb=0.0)
    u7, _ = build_common_ref_contrasts(df_u, "dose", True, "design", r_override=0.90, r_limb=0.70)
    assert np.isclose(u7["v_d_lnVR"].iloc[0], u0["v_d_lnVR"].iloc[0], atol=1e-12)
    print("[PASS] test_textbook_and_unilateral_rescaling")


def test_delta_sd_filters_and_outcome_dim() -> None:
    p_act, _, _, _, _ = load_pelland()
    r_act, _, _, _ = load_robinson()
    # Corrupted delta.sd / delta.mean rows must be excluded from ri_raw and delta_sd_rec
    assert p_act.loc[(p_act["raw_study_id"] == "1") & (p_act["measure"] == "Biceps MT") & (p_act["group"] == 2), "ri_raw"].isna().all()
    assert r_act.loc[(r_act["study_id"] == "8") & (r_act["group"] == 20), "ri_raw"].isna().all()
    assert r_act.loc[r_act["study_id"] == "14", "ri_raw"].isna().all()
    assert r_act.loc[r_act["study_id"] == "21", "ri_raw"].isna().all()
    assert r_act.loc[(r_act["study_id"] == "19") & (r_act["measure"].str.contains("Type 2")), "ri_raw"].isna().all()
    assert p_act.loc[(p_act["raw_study_id"] == "67") & (p_act["measure"].str.contains("Type II")) & (p_act["group"] == 1), "ri_raw"].isna().all()

    # Explicit outcome dimensionality mapping
    assert classify_outcome_dim("Rectus Femoris Circumference (Ultrasound)", True) == "1D_thickness"
    assert classify_outcome_dim("Pectoralis Major (B-mode US)", True) == "1D_thickness"
    try:
        classify_outcome_dim("Unknown Mystery Metric", True)
        raise AssertionError("Expected ValueError for unmapped outcome dimensionality")
    except ValueError:
        pass
    print("[PASS] test_delta_sd_filters_and_outcome_dim")


def test_coherent_sampling_covariance_and_pd() -> None:
    # Analytical check of all 4 covariance cases at rho=0.6
    v_hi = np.array([1.0, 1.0, 1.0, 1.0, 1.0])
    v_lo = np.array([1.0, 1.0, 1.0, 1.0, 1.0])
    v = v_hi + v_lo
    hi = np.array(["A", "B", "A", "B", "D"])
    lo = np.array(["R", "R", "R", "R", "E"])
    ms = np.array(["M1", "M1", "M2", "M2", "M1"])
    _, S_list = build_sampling_blocks(v, np.zeros(5), rho=0.6, arm_high_id=hi, arm_low_id=lo, measure=ms, v_hi=v_hi, v_lo=v_lo)
    S = S_list[0]
    assert np.isclose(S[0, 1], 1.0, atol=1e-12)   # same-measure shared-ref: +v_lo
    assert np.isclose(S[0, 2], 1.2, atol=1e-12)   # cross-measure same arm pair: rho*(v_hi + v_lo)
    assert np.isclose(S[0, 3], 0.6, atol=1e-12)   # cross-measure shared-ref-only: rho*v_lo
    assert np.isclose(S[0, 4], 0.0, atol=1e-12)   # disjoint arms: 0

    # Strict PD across all rho in [0.0, 0.9] on all contrast CSVs including H2 spanning trees (no clamping)
    for csv_name in ["pelland_contrasts.csv", "robinson_contrasts.csv", "robinson_h2_direct_pairs.csv", "robinson_h2_0_2_pairs.csv"]:
        df = pd.read_csv(ROOT / "results/tables" / csv_name, dtype={"study_id": str})
        for rho in [0.0, 0.2, 0.4, 0.6, 0.8, 0.9]:
            for metric in ["d_lnVR", "d_lnCVR"]:
                me = min_sampling_eigenvalue(
                    df[f"v_{metric}"].to_numpy(dtype=float), df["study_id"].to_numpy(), rho=rho,
                    arm_high_id=df["arm_high_id"].to_numpy(), arm_low_id=df["arm_low_id"].to_numpy(),
                    measure=df["measure"].to_numpy(),
                    v_hi=df[f"v_hi_{metric}"].to_numpy(dtype=float),
                    v_lo=df[f"v_lo_{metric}"].to_numpy(dtype=float),
                )
                assert me > 0.0, f"Non-PD {csv_name} {metric} at rho={rho}: min_eig={me}"
    print("[PASS] test_coherent_sampling_covariance_and_pd")


def test_factorial_strata_and_pairing_audit() -> None:
    p_c = pd.read_csv(ROOT / "results/tables/pelland_contrasts.csv", dtype={"study_id": str})
    r_c = pd.read_csv(ROOT / "results/tables/robinson_contrasts.csv", dtype={"study_id": str})

    # Longo 2022 merged into single paper cluster (J=19 unique papers in Pelland), mixed design, paired within stratum
    assert p_c["study_id"].nunique() == 19, f"Expected Pelland J=19, got {p_c['study_id'].nunique()}"
    assert "2_3" in set(p_c["study_id"])
    assert (p_c.loc[p_c["study_id"] == "2_3", "design"] == "mixed").all()
    assert bool(p_c.loc[p_c["study_id"] == "2_3", "is_paired_limbs"].all())
    # Barcelos 2018 and Van Vossel 2023 must NOT apply r_limb scaling
    assert not bool(p_c.loc[p_c["study_id"] == "38", "is_paired_limbs"].any())
    assert not bool(p_c.loc[p_c["study_id"] == "67", "is_paired_limbs"].any())

    # Retained 6 tied-reference contrasts in Robinson (Da Silva=5, Sampson=1 -> k=77)
    assert len(r_c) == 77, f"Expected Robinson k=77 with tied refs, got {len(r_c)}"
    assert r_c["lab_id"].nunique() == 17, f"Expected J_lab=17 overall, got {r_c['lab_id'].nunique()}"
    r12 = r_c[(r_c["n_high"] >= 12) & (r_c["n_low"] >= 12)]
    assert r12["lab_id"].nunique() == 4, f"Expected J_lab=4 in n>=12, got {r12['lab_id'].nunique()}"

    # Rissanen 2022 (study_id=17): strictly within-sex (no large baseline mean gaps)
    riss = r_c[r_c["study_id"] == "17"]
    assert len(riss) == 2 and set(riss["stratum_id"]) == {"male", "female"}
    mean_pre_gap = (riss["lnVR_pre"] - riss["lnCVR_pre"]).abs().max()
    assert mean_pre_gap < 0.15, f"Cross-sex baseline gap detected in Rissanen: {mean_pre_gap}"

    # Lasevicius 2019 (study_id=9): strictly within-load, both paired n_high==n_low
    las = r_c[r_c["study_id"] == "9"]
    assert len(las) == 2 and set(las["stratum_id"]) == {"80pct", "30pct"}
    assert bool((las["n_high"] == las["n_low"]).all()) and bool(las["is_paired_limbs"].all())

    # Nobrega 2017 (study_id=14): strictly within 80% load stratum (30% arms both avg.rir=0.0)
    nob = r_c[r_c["study_id"] == "14"]
    assert len(nob) == 1 and nob["stratum_id"].iloc[0] == "80pct"
    assert bool(nob["is_paired_limbs"].all()) and nob["n_high"].iloc[0] == nob["n_low"].iloc[0]
    print("[PASS] test_factorial_strata_and_pairing_audit")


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
    assert res2["pi_low"] is None and res2["pi_high"] is None, "Slope models must suppress prediction intervals"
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

    def check_pair(name: str, p_res: dict, r_res: dict, tol_est: float = 0.002, tol_se: float = 0.002, tol_df: float = 0.25) -> None:
        nonlocal max_est_diff, max_se_diff, max_df_diff
        ed = abs(p_res["est"] - r_res["est"])
        sd = abs(p_res["se"] - r_res["se"])
        dd = abs(p_res["df_satt"] - r_res["df_satt"])
        max_est_diff = max(max_est_diff, ed)
        max_se_diff = max(max_se_diff, sd)
        max_df_diff = max(max_df_diff, dd)
        assert ed < tol_est, f"Mismatch est {name}: py={p_res['est']} vs R={r_res['est']} (diff={ed:.3e})"
        assert sd < tol_se, f"Mismatch se {name}: py={p_res['se']} vs R={r_res['se']} (diff={sd:.3e})"
        assert dd < tol_df, f"Mismatch df {name}: py={p_res['df_satt']} vs R={r_res['df_satt']} (diff={dd:.3e})"

    # 10 primary models
    for ds in ["pelland", "robinson"]:
        for m in ["lnVR_post", "lnCVR_post", "d_lnVR", "d_lnCVR", "d_lnRR"]:
            check_pair(f"primary.{ds}.{m}", py["primary"][ds][m], rr["primary"][ds][m])

    # 8 additional models (log2, H2 direct 0-1 & 0-2 both outcomes, Robinson n>=12 both outcomes)
    for name, p_res in [
        ("pelland_log2_dose_d_lnVR", py["dose_origin_regression"]["pelland_d_lnVR_per_doubling"]),
        ("pelland_log2_dose_d_lnCVR", py["dose_origin_regression"]["pelland_d_lnCVR_per_doubling"]),
        ("robinson_h2_direct_d_lnVR", py["hypotheses_d_lnVR"]["H2_rir_fatigue_direct_0_1_vs_2_5"]),
        ("robinson_h2_direct_d_lnCVR", py["hypotheses"]["H2_rir_fatigue_direct_0_1_vs_2_5"]),
        ("robinson_h2_0_2_d_lnVR", py["hypotheses_d_lnVR"]["H2_rir_fatigue_0_2_vs_gt2_5"]),
        ("robinson_h2_0_2_d_lnCVR", py["hypotheses"]["H2_rir_fatigue_0_2_vs_gt2_5"]),
        ("robinson_n_ge_12_d_lnVR", add["large_trial_subsets"]["robinson_n_ge_12_d_lnVR"]),
        ("robinson_n_ge_12_d_lnCVR", add["large_trial_subsets"]["robinson_n_ge_12_d_lnCVR"]),
    ]:
        check_pair(f"additional.{name}", p_res, rr["additional"][name])

    # 8 conditional ANCOVA models (intercept & baseline slope; both lnVR and lnCVR)
    for k in [
        "pelland_overall_lnVR", "pelland_overall_lnCVR",
        "robinson_overall_lnVR", "robinson_overall_lnCVR",
        "robinson_n_ge_12_lnVR", "robinson_n_ge_12_lnCVR",
        "robinson_n_lt_12_lnVR", "robinson_n_lt_12_lnCVR",
    ]:
        check_pair(f"ancova.{k}.icpt", add["ancova_subgroups"][k]["intercept"], rr["ancova"][k]["intercept"])
        check_pair(f"ancova.{k}.beta_pre", add["ancova_subgroups"][k]["beta_pre"], rr["ancova"][k]["beta_pre"])
        if k.endswith("_lnCVR"):
            assert "implied_r_eff" not in add["ancova_subgroups"][k], f"Unexpected implied_r_eff in {k}"

    # 4 3-level lab-clustered models
    for k in ["overall_d_lnVR", "overall_d_lnCVR", "n_ge_12_d_lnVR", "n_ge_12_d_lnCVR"]:
        check_pair(f"lab3.{k}", add["robinson_lab_clustered_3level"][k], rr["lab_clustered_3level"][k])

    # 4 arm_uid-blocked continuous regressions
    for k in ["pelland_lnVR_per_10sets", "pelland_lnCVR_per_10sets", "robinson_lnVR_per_3rir", "robinson_lnCVR_per_3rir"]:
        check_pair(f"arm.{k}", py["protocol_sec5_arm_continuous"][k], rr["arm_continuous"][k])

    # 2 FE-CR2 models (4 parameters) — symmetric A_j gives near-machine-precision match!
    for km in ["pelland_per_10sets", "robinson_per_3rir"]:
        for pk in ["beta_ln_mean_post", "beta_dose_per_unit"]:
            check_pair(f"fe.{km}.{pk}", py["mean_variance_regression"][km][pk], rr["mean_variance_regression"][km][pk],
                       tol_est=1e-6, tol_se=1e-5, tol_df=1e-4)

    assert py["meta"]["study_overlap_count"] == 0, "Expected 0 study overlap"
    print(
        f"[PASS] test_python_vs_r_crosscheck (34 REML+CR2 + 4 FE-CR2 params match metafor+clubSandwich! "
        f"max |Δest|={max_est_diff:.2e}, |Δse|={max_se_diff:.2e}, |Δdf|={max_df_diff:.3f})"
    )


def main() -> None:
    test_textbook_and_unilateral_rescaling()
    test_delta_sd_filters_and_outcome_dim()
    test_coherent_sampling_covariance_and_pd()
    test_factorial_strata_and_pairing_audit()
    test_cr2_and_satterthwaite_df()
    test_excess_sd_ir()
    test_python_vs_r_crosscheck()
    print("\nALL VERIFICATION & R CROSS-CHECK TESTS PASSED (7/7).")


if __name__ == "__main__":
    main()
