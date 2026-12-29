"""Generate manuscript figures in results/figures/."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES_DIR = ROOT / "results/tables"
FIGURES_DIR = ROOT / "results/figures"
SUMMARY_JSON = ROOT / "results/summary.json"
ADD_JSON = ROOT / "results/additional_checks.json"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 300,
    }
)


def make_fig1(summary: dict) -> None:
    metrics = [
        ("lnVR_post", "Post-training lnVR\n(SD ratio)"),
        ("lnCVR_post", "Post-training lnCVR\n(CV ratio)"),
        ("d_lnVR", "Baseline-adjusted ΔlnVR\n(Post − Pre SD ratio)"),
        ("d_lnCVR", "Baseline-adjusted ΔlnCVR\n(Post − Pre CV ratio)"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True)
    panels = [
        ("pelland", "A. Weekly Volume (Higher vs. Lower Sets)", "#1f77b4"),
        ("robinson", "B. Proximity to Failure (Closer vs. Further RIR)", "#d95f02"),
    ]

    y_pos = np.arange(len(metrics))[::-1]
    for ax, (ds, title, color) in zip(axes, panels):
        ax.axvline(0.0, color="black", linestyle="--", linewidth=1.0)

        for y, (m_key, _) in zip(y_pos, metrics):
            r = summary["primary"][ds][m_key]
            ax.errorbar(
                r["est"],
                y,
                xerr=[[r["est"] - r["ci_low"]], [r["ci_high"] - r["est"]]],
                fmt="o",
                color=color,
                ecolor=color,
                elinewidth=2.0,
                capsize=4,
                markersize=7,
            )
            txt = f"{r['est']:+.3f} [{r['ci_low']:+.3f}, {r['ci_high']:+.3f}]"
            ax.text(r["ci_high"] + 0.012, y, txt, va="center", fontsize=8.5)

        J = summary["primary"][ds]["d_lnCVR"]["J"]
        k = summary["primary"][ds]["d_lnCVR"]["k"]
        ax.set_title(f"{title}\n(J = {J} studies, k = {k} contrasts)")
        ax.set_xlabel("Log Ratio (CR2 95% CI)\n← Narrower at higher dose  |  Wider at higher dose →")
        ax.set_xlim(-0.28, 0.52)
        ax.grid(axis="x", alpha=0.25)

    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels([lbl for _, lbl in metrics])
    fig.suptitle("Primary Within-Study High-Dose vs. Low-Dose Variability Contrasts", fontsize=12.5, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "fig1_primary_contrasts.png", bbox_inches="tight")
    plt.close(fig)


def _plot_bucket_curve(ax, buckets, bucket_x, key, transform_pct=False, label="Bucket pooled (95% CI)"):
    bx, by, blo, bhi, dfs = [], [], [], [], []
    for b in buckets:
        r = b[key]
        if np.isfinite(r["est"]):
            x = bucket_x[b["bucket"]]
            if transform_pct:
                y = (np.exp(r["est"]) - 1.0) * 100.0
                lo = (np.exp(r["est"]) - np.exp(r["ci_low"])) * 100.0
                hi = (np.exp(r["ci_high"]) - np.exp(r["est"])) * 100.0
            else:
                y = r["est"]
                lo = r["est"] - r["ci_low"]
                hi = r["ci_high"] - r["est"]
            bx.append(x)
            by.append(y)
            blo.append(lo)
            bhi.append(hi)
            dfs.append(r["df_satt"])
    ax.plot(bx, by, "-", color="black", linewidth=1.8, zorder=3)
    labeled_ok = False
    labeled_lowdf = False
    for x, y, lo, hi, df in zip(bx, by, blo, bhi, dfs):
        low_df = np.isfinite(df) and df < 4.0
        lbl = None
        if not low_df and not labeled_ok:
            lbl = label
            labeled_ok = True
        elif low_df and not labeled_lowdf:
            lbl = "Bucket df < 4 (unreliable)*"
            labeled_lowdf = True
        ax.errorbar(
            x, y, yerr=[[lo], [hi]],
            fmt="s", color="black", ecolor="black",
            mfc="white" if low_df else "black", mew=1.5,
            linewidth=1.8, capsize=4, markersize=6, label=lbl, zorder=4,
        )
        if low_df:
            ax.text(x, y + hi + (0.45 if transform_pct else 0.025), "*", ha="center", va="bottom", fontsize=11, fontweight="bold", color="black")


def make_fig2(summary: dict) -> None:
    arms = pd.read_csv(TABLES_DIR / "pelland_arms.csv")

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.2, 7.2), sharex=True)
    buckets = summary["arm_buckets"]["pelland"]
    bucket_x = {"<=5": 3.5, "6-15": 10.5, "16-17": 16.5, ">=18": 26.0}

    for ax in (ax1, ax2):
        ax.axvspan(0, 5.5, color="#f0f4f8", alpha=0.7)
        ax.axvspan(17.5, 47, color="#fff3e0", alpha=0.6)
        ax.axvline(5.5, color="#90a4ae", linestyle=":", linewidth=1)
        ax.axvline(17.5, color="#ef6c00", linestyle="--", linewidth=1)

    # Top: Mean hypertrophy (% change)
    for status, color, marker in [("trained", "#1565c0", "o"), ("untrained", "#78909c", "^")]:
        sub = arms[arms["train.status"].str.lower() == status]
        pct = (np.exp(sub["lnRR_paired"]) - 1.0) * 100.0
        ax1.scatter(sub["sets.week.fractional"], pct, alpha=0.45, s=28, color=color, marker=marker, label=status.capitalize())

    _plot_bucket_curve(ax1, buckets, bucket_x, "lnRR", transform_pct=True, label="Bucket pooled mean (95% CI)")
    ax1.axhline(0, color="gray", linestyle="-", linewidth=0.8)
    ax1.set_ylabel("Mean Hypertrophy (% Δ)")
    ax1.set_title("A. Weekly Set Volume vs. Mean Hypertrophy")
    ax1.legend(loc="upper left", frameon=True, fontsize=8.2)
    ax1.grid(alpha=0.2)

    # Bottom: Variability shift (lnCVR_paired)
    ax2.axhline(0, color="black", linestyle="--", linewidth=1)
    for status, color, marker in [("trained", "#1565c0", "o"), ("untrained", "#78909c", "^")]:
        sub = arms[arms["train.status"].str.lower() == status]
        ax2.scatter(sub["sets.week.fractional"], sub["lnCVR_paired"], alpha=0.45, s=28, color=color, marker=marker, label=status.capitalize())

    _plot_bucket_curve(ax2, buckets, bucket_x, "lnCVR", transform_pct=False, label="Bucket pooled lnCVR (95% CI)")
    ax2.text(2.7, 0.44, "Low\n(≤5)", ha="center", fontsize=8.5, color="#455a64")
    ax2.text(11.5, 0.44, "Moderate\n(6–15)", ha="center", fontsize=8.5, color="#455a64")
    ax2.text(31.0, 0.44, "High-Volume Zone (≥18 sets/wk)", ha="center", fontsize=8.5, color="#e65100", fontweight="bold")
    ax2.set_xlabel("Fractional Weekly Sets per Muscle Group")
    ax2.set_ylabel("Pre-to-Post Variability Shift (lnCVR)")
    ax2.set_title("B. Weekly Set Volume vs. Pre-to-Post Variability Shift (lnCVR)")
    ax2.set_xlim(0, 47)
    y_lo2 = min(-0.68, float(arms["lnCVR_paired"].min()) - 0.06)
    y_hi2 = max(0.55, float(arms["lnCVR_paired"].max()) + 0.08)
    ax2.set_ylim(y_lo2, y_hi2)
    ax2.legend(loc="lower right", frameon=True, fontsize=7.8, ncol=2)
    ax2.grid(alpha=0.2)

    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "fig2_volume_dose_response.png", bbox_inches="tight")
    plt.close(fig)


def make_fig3(summary: dict) -> None:
    arms = pd.read_csv(TABLES_DIR / "robinson_arms.csv")

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.2, 7.2), sharex=True)
    buckets = summary["arm_buckets"]["robinson"]
    bucket_x = {"0 RIR": 0.0, "0.1-2 RIR": 1.0, "2.1-5 RIR": 3.5, "5.1-10 RIR": 7.5, ">10 RIR": 14.0}

    for ax in (ax1, ax2):
        ax.axvspan(-0.5, 1.5, color="#ffebee", alpha=0.6)
        ax.axvspan(1.5, 5.2, color="#f0f4f8", alpha=0.7)
        ax.axvline(1.5, color="#c62828", linestyle="--", linewidth=1)
        ax.axvline(5.2, color="#78909c", linestyle=":", linewidth=1)

    for status, color, marker in [("trained", "#d95f02", "o"), ("untrained", "#78909c", "^")]:
        sub = arms[arms["train.status"].str.lower() == status]
        pct = (np.exp(sub["lnRR_paired"]) - 1.0) * 100.0
        ax1.scatter(sub["avg.rir"], pct, alpha=0.45, s=28, color=color, marker=marker, label=status.capitalize())

    _plot_bucket_curve(ax1, buckets, bucket_x, "lnRR", transform_pct=True, label="Bucket pooled mean (95% CI)")
    ax1.axhline(0, color="gray", linestyle="-", linewidth=0.8)
    ax1.set_ylabel("Mean Hypertrophy (% Δ)")
    ax1.set_title("A. Proximity to Failure (RIR) vs. Mean Hypertrophy")
    ax1.legend(loc="upper right", frameon=True, fontsize=8.2)
    ax1.grid(alpha=0.2)

    ax2.axhline(0, color="black", linestyle="--", linewidth=1)
    for status, color, marker in [("trained", "#d95f02", "o"), ("untrained", "#78909c", "^")]:
        sub = arms[arms["train.status"].str.lower() == status]
        ax2.scatter(sub["avg.rir"], sub["lnCVR_paired"], alpha=0.45, s=28, color=color, marker=marker, label=status.capitalize())

    _plot_bucket_curve(ax2, buckets, bucket_x, "lnCVR", transform_pct=False, label="Bucket pooled lnCVR (95% CI)")
    lo_min = min(b["lnCVR"]["ci_low"] for b in buckets if np.isfinite(b["lnCVR"]["ci_low"]))
    y_lo = min(-0.95, lo_min - 0.08, float(arms["lnCVR_paired"].min()) - 0.08)
    y_hi = max(0.62, float(arms["lnCVR_paired"].max()) + 0.12)
    ax2.text(0.5, y_hi - 0.16, "Fatigue\n(0–1 RIR)", ha="center", fontsize=8.2, color="#b71c1c", fontweight="bold")
    ax2.text(3.4, y_hi - 0.16, "Moderate\n(2–5 RIR)", ha="center", fontsize=8.2, color="#455a64")
    ax2.text(12.5, y_hi - 0.12, "Far from Failure (>5 RIR)", ha="center", fontsize=8.2, color="#455a64")
    ax2.set_xlabel("Average Repetitions in Reserve (RIR) — Lower = Closer to Failure")
    ax2.set_ylabel("Pre-to-Post Variability Shift (lnCVR)")
    ax2.set_title("B. Proximity to Failure (RIR) vs. Pre-to-Post Variability Shift (lnCVR)")
    ax2.set_xlim(-0.8, 22)
    ax2.set_ylim(y_lo, y_hi)
    ax2.legend(loc="lower right", frameon=True, fontsize=7.8, ncol=2)
    ax2.grid(alpha=0.2)

    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "fig3_rir_dose_response.png", bbox_inches="tight")
    plt.close(fig)


def make_fig4(summary: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 7.6))

    for ax, ds, title, col_cvr, col_vr in [
        (axes[0], "pelland", "A. Volume (Pelland) — ΔlnVR & ΔlnCVR Sensitivity", "#1f77b4", "#5c9bd1"),
        (axes[1], "robinson", "B. Proximity to Failure (Robinson) — ΔlnVR & ΔlnCVR Sensitivity", "#d95f02", "#e8985e"),
    ]:
        specs_cvr = summary["sensitivity_d_lnCVR"][ds]
        specs_vr = summary["sensitivity_d_lnVR"][ds]
        y_pos = np.arange(len(specs_cvr))[::-1]
        ax.axvline(0.0, color="black", linestyle="--", linewidth=1)

        for i, (y, r_cvr, r_vr) in enumerate(zip(y_pos, specs_cvr, specs_vr)):
            if np.isfinite(r_vr["est"]):
                ax.errorbar(
                    r_vr["est"], y + 0.16,
                    xerr=[[r_vr["est"] - r_vr["ci_low"]], [r_vr["ci_high"] - r_vr["est"]]],
                    fmt="s", color=col_vr, ecolor=col_vr, mfc="white", mew=1.4,
                    elinewidth=1.4, capsize=2.8, markersize=5.2,
                    label="ΔlnVR (SD ratio)" if i == 0 else None,
                )
            if np.isfinite(r_cvr["est"]):
                ax.errorbar(
                    r_cvr["est"], y - 0.16,
                    xerr=[[r_cvr["est"] - r_cvr["ci_low"]], [r_cvr["ci_high"] - r_cvr["est"]]],
                    fmt="o", color=col_cvr, ecolor=col_cvr,
                    elinewidth=1.7, capsize=3.0, markersize=5.6,
                    label="ΔlnCVR (CV ratio)" if i == 0 else None,
                )
                right_x = max(r_cvr["ci_high"], r_vr["ci_high"] if np.isfinite(r_vr["ci_high"]) else r_cvr["ci_high"])
                ax.text(right_x + 0.012, y, f"{r_vr['est']:+.3f} / {r_cvr['est']:+.3f} (J={r_cvr['J']})", va="center", fontsize=7.6)

        ax.set_yticks(y_pos)
        ax.set_yticklabels([r["spec"] for r in specs_cvr], fontsize=8.4)
        ax.set_xlabel("Baseline-Adjusted Log Ratio (CR2 95% CI)")
        ax.set_title(title)
        ax.set_xlim(-0.32, 0.56)
        ax.grid(axis="x", alpha=0.2)
        ax.legend(loc="lower left", frameon=True, fontsize=8.0)

    fig.suptitle("Sensitivity Analysis of Baseline-Adjusted ΔlnVR and ΔlnCVR Across Specifications", fontsize=12.5, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "fig4_sensitivity_analysis.png", bbox_inches="tight")
    plt.close(fig)


def make_fig5(summary: dict, add: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 8.6))

    p_J = summary["meta"]["pelland_J"]
    r_J = summary["meta"]["robinson_J"]
    for ax, ds, title, base_col in [
        (axes[0], "pelland", f"A. Weekly Volume (Pelland; J = {p_J})", "#1f77b4"),
        (axes[1], "robinson", f"B. Proximity to Failure (Robinson; J = {r_J})", "#d95f02"),
    ]:
        rows = add["per_study_summary"][ds]
        y_pos = np.arange(len(rows))[::-1]
        pooled = summary["primary"][ds]["d_lnCVR"]["est"]

        ax.axvline(0.0, color="black", linestyle="-", linewidth=0.9, alpha=0.7)
        ax.axvline(pooled, color=base_col, linestyle="--", linewidth=1.2, alpha=0.85, label=f"Pooled ΔlnCVR ({pooled:+.3f})")

        # Divider between n >= 12 and n < 12
        n12_idx = [i for i, r in enumerate(rows) if r["n_min"] >= 12]
        x_lim = (-1.15, 0.90) if ds == "pelland" else (-1.35, 0.98)
        if n12_idx and len(n12_idx) < len(rows):
            div_y = y_pos[n12_idx[-1]] - 0.5
            ax.axhline(div_y, color="#546e7a", linestyle=":", linewidth=1.1)
            ax.text(x_lim[1] - 0.03, div_y + 0.16, "n ≥ 12 per arm ↑", ha="right", va="bottom", fontsize=7.6, color="#37474f",
                    bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.85))
            ax.text(x_lim[1] - 0.03, div_y - 0.16, "n < 12 per arm ↓", ha="right", va="top", fontsize=7.6, color="#37474f",
                    bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.85))

        upo_labeled = False
        other_labeled = False
        for y, r in zip(y_pos, rows):
            m = r["d_lnCVR"]
            is_upo = r.get("is_upo_lab", False)
            col = "#b71c1c" if is_upo else base_col
            fmt = "D" if is_upo else "o"
            lbl = None
            if is_upo and not upo_labeled:
                lbl = "UPO velocity-loss lab (4 trials)"
                upo_labeled = True
            elif (not is_upo) and not other_labeled:
                lbl = "Study IVW ΔlnCVR (95% CI)"
                other_labeled = True
            ax.errorbar(
                m["est"], y,
                xerr=[[m["est"] - m["ci_low"]], [m["ci_high"] - m["est"]]],
                fmt=fmt, color=col, ecolor=col,
                elinewidth=1.3, capsize=2.5, markersize=5.2, label=lbl,
            )

        def _fmt_label(r: dict) -> str:
            sid = str(r["study_id"])
            lbl = str(r["study_label"]).strip()
            if ds == "robinson" and sid == "3":
                return f"Pareja-Blanco (2020, squat) (n≥{r['n_min']})"
            if ds == "robinson" and sid == "5":
                return f"Pareja-Blanco (2020, bench) (n≥{r['n_min']})"
            fixes = {
                "Parjea Blanco (2017)": "Pareja-Blanco (2017)",
                "Almedia Bergamasco (2022)": "Almeida Bergamasco (2022)",
            }
            lbl = fixes.get(lbl, lbl)
            # Harmonize Pelland "Author 2019" -> "Author (2019)"
            if "(" not in lbl:
                parts = lbl.rsplit(" ", 1)
                if len(parts) == 2 and parts[1].isdigit() and len(parts[1]) == 4:
                    lbl = f"{parts[0]} ({parts[1]})"
            return f"{lbl} (n≥{r['n_min']})"

        labels = [_fmt_label(r) for r in rows]
        ax.set_yticks(y_pos)
        ax.set_yticklabels(labels, fontsize=7.6)
        ax.set_xlabel("Study-Level Baseline-Adjusted ΔlnCVR (95% CI)")
        ax.set_title(title)
        ax.set_xlim(*x_lim)
        ax.grid(axis="x", alpha=0.2)
        ax.legend(loc="lower left" if ds == "pelland" else "upper left", frameon=True, fontsize=7.5)

    fig.suptitle("Per-Study Baseline-Adjusted ΔlnCVR Sorted by Minimum Arm Sample Size", fontsize=12.5, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "fig5_study_forest.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    with open(SUMMARY_JSON) as f:
        summary = json.load(f)
    with open(ADD_JSON) as f:
        add = json.load(f)
    make_fig1(summary)
    make_fig2(summary)
    make_fig3(summary)
    make_fig4(summary)
    make_fig5(summary, add)
    print("Generated 5 figures in", FIGURES_DIR)


if __name__ == "__main__":
    main()
