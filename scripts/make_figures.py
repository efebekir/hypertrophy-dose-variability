"""Generate 4 publication-grade figures from results/summary.json and results/tables/*.csv."""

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
    eq = float(np.log(1.10))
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
        ax.axvspan(-eq, eq, color="#e6f2e6", alpha=0.8, label="±10% reference band (|ΔlnCVR| ≤ 0.095)")
        ax.axvline(0.0, color="black", linestyle="--", linewidth=1.0)
        ax.axvline(-eq, color="#2e7d32", linestyle=":", linewidth=0.9)
        ax.axvline(eq, color="#2e7d32", linestyle=":", linewidth=0.9)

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
        ax.set_xlabel("Log Ratio (Higher Dose vs. Lower Dose, CR2 95% CI)")
        ax.set_xlim(-0.28, 0.52)
        ax.grid(axis="x", alpha=0.25)

    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels([lbl for _, lbl in metrics])
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.52, 0.96), frameon=False, fontsize=9)
    fig.suptitle("Primary Within-Study High-Dose vs. Low-Dose Variability Contrasts", fontsize=12.5, fontweight="bold", y=1.02)
    plt.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(FIGURES_DIR / "fig1_primary_contrasts.png", bbox_inches="tight")
    plt.close(fig)


def make_fig2(summary: dict) -> None:
    arms = pd.read_csv(TABLES_DIR / "pelland_arms.csv")
    eq = float(np.log(1.10))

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

    bx, by, blo, bhi = [], [], [], []
    for b in buckets:
        r = b["lnRR"]
        if np.isfinite(r["est"]):
            bx.append(bucket_x[b["bucket"]])
            by.append((np.exp(r["est"]) - 1.0) * 100.0)
            blo.append((np.exp(r["est"]) - np.exp(r["ci_low"])) * 100.0)
            bhi.append((np.exp(r["ci_high"]) - np.exp(r["est"])) * 100.0)
    ax1.errorbar(bx, by, yerr=[blo, bhi], fmt="s-", color="black", linewidth=2, capsize=4, markersize=6, label="Bucket pooled mean (95% CI)")
    ax1.axhline(0, color="gray", linestyle="-", linewidth=0.8)
    ax1.set_ylabel("Mean Hypertrophy (% Δ)")
    ax1.set_title("A. Weekly Set Volume vs. Mean Hypertrophy (Sanity Check)")
    ax1.legend(loc="upper left", frameon=True, fontsize=8.5)
    ax1.grid(alpha=0.2)

    # Bottom: Variability shift (lnCVR_paired)
    ax2.axhspan(-eq, eq, color="#e6f2e6", alpha=0.55)
    ax2.axhline(0, color="black", linestyle="--", linewidth=1)
    for status, color, marker in [("trained", "#1565c0", "o"), ("untrained", "#78909c", "^")]:
        sub = arms[arms["train.status"].str.lower() == status]
        ax2.scatter(sub["sets.week.fractional"], sub["lnCVR_paired"], alpha=0.45, s=28, color=color, marker=marker)

    bx, by, blo, bhi = [], [], [], []
    for b in buckets:
        r = b["lnCVR"]
        if np.isfinite(r["est"]):
            bx.append(bucket_x[b["bucket"]])
            by.append(r["est"])
            blo.append(r["est"] - r["ci_low"])
            bhi.append(r["ci_high"] - r["est"])
    ax2.errorbar(bx, by, yerr=[blo, bhi], fmt="s-", color="black", linewidth=2, capsize=4, markersize=6, label="Bucket pooled lnCVR (95% CI)")
    ax2.text(2.7, 0.36, "Low\n(≤5)", ha="center", fontsize=8.5, color="#455a64")
    ax2.text(11.5, 0.36, "Moderate\n(6–15)", ha="center", fontsize=8.5, color="#455a64")
    ax2.text(31.0, 0.36, "High-Volume Zone (≥18 sets/wk)", ha="center", fontsize=8.5, color="#e65100", fontweight="bold")
    ax2.set_xlabel("Fractional Weekly Sets per Muscle Group")
    ax2.set_ylabel("Pre-to-Post Variability Shift (lnCVR)")
    ax2.set_title("B. Weekly Set Volume vs. Inter-Individual Variability (Testing H1)")
    ax2.set_xlim(0, 47)
    ax2.set_ylim(-0.45, 0.45)
    ax2.grid(alpha=0.2)

    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "fig2_volume_dose_response.png", bbox_inches="tight")
    plt.close(fig)


def make_fig3(summary: dict) -> None:
    arms = pd.read_csv(TABLES_DIR / "robinson_arms.csv")
    eq = float(np.log(1.10))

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

    bx, by, blo, bhi = [], [], [], []
    for b in buckets:
        r = b["lnRR"]
        if np.isfinite(r["est"]):
            bx.append(bucket_x[b["bucket"]])
            by.append((np.exp(r["est"]) - 1.0) * 100.0)
            blo.append((np.exp(r["est"]) - np.exp(r["ci_low"])) * 100.0)
            bhi.append((np.exp(r["ci_high"]) - np.exp(r["est"])) * 100.0)
    ax1.errorbar(bx, by, yerr=[blo, bhi], fmt="s-", color="black", linewidth=2, capsize=4, markersize=6, label="Bucket pooled mean (95% CI)")
    ax1.axhline(0, color="gray", linestyle="-", linewidth=0.8)
    ax1.set_ylabel("Mean Hypertrophy (% Δ)")
    ax1.set_title("A. Proximity to Failure (RIR) vs. Mean Hypertrophy (Testing H2 Stimulus Curve)")
    ax1.legend(loc="upper right", frameon=True, fontsize=8.5)
    ax1.grid(alpha=0.2)

    ax2.axhspan(-eq, eq, color="#e6f2e6", alpha=0.55)
    ax2.axhline(0, color="black", linestyle="--", linewidth=1)
    for status, color, marker in [("trained", "#d95f02", "o"), ("untrained", "#78909c", "^")]:
        sub = arms[arms["train.status"].str.lower() == status]
        ax2.scatter(sub["avg.rir"], sub["lnCVR_paired"], alpha=0.45, s=28, color=color, marker=marker)

    bx, by, blo, bhi = [], [], [], []
    for b in buckets:
        r = b["lnCVR"]
        if np.isfinite(r["est"]):
            bx.append(bucket_x[b["bucket"]])
            by.append(r["est"])
            blo.append(r["est"] - r["ci_low"])
            bhi.append(r["ci_high"] - r["est"])
    ax2.errorbar(bx, by, yerr=[blo, bhi], fmt="s-", color="black", linewidth=2, capsize=4, markersize=6)
    ax2.text(0.5, 0.36, "Fatigue\n(0–1 RIR)", ha="center", fontsize=8.2, color="#b71c1c", fontweight="bold")
    ax2.text(3.4, 0.36, "Moderate\n(2–5 RIR)", ha="center", fontsize=8.2, color="#455a64")
    ax2.text(12.5, 0.36, "Far from Failure (>5 RIR)", ha="center", fontsize=8.2, color="#455a64")
    ax2.set_xlabel("Average Repetitions in Reserve (RIR) — Lower = Closer to Failure")
    ax2.set_ylabel("Pre-to-Post Variability Shift (lnCVR)")
    ax2.set_title("B. Proximity to Failure vs. Inter-Individual Variability (Testing H2 Fatigue Zone)")
    ax2.set_xlim(-0.8, 22)
    ax2.set_ylim(-0.45, 0.45)
    ax2.grid(alpha=0.2)

    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "fig3_rir_dose_response.png", bbox_inches="tight")
    plt.close(fig)


def make_fig4(summary: dict) -> None:
    eq = float(np.log(1.10))
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 6.8))

    for ax, ds, title, color in [
        (axes[0], "pelland", "A. Volume (Pelland) — ΔlnCVR & ΔlnVR Sensitivity", "#1f77b4"),
        (axes[1], "robinson", "B. Proximity to Failure (Robinson) — ΔlnCVR & ΔlnVR Sensitivity", "#d95f02"),
    ]:
        specs = summary["sensitivity_d_lnCVR"][ds]
        specs_vr = summary["sensitivity_d_lnVR"][ds]
        y_pos = np.arange(len(specs))[::-1]
        ax.axvspan(-eq, eq, color="#e6f2e6", alpha=0.8)
        ax.axvline(0.0, color="black", linestyle="--", linewidth=1)
        ax.axvline(-eq, color="#2e7d32", linestyle=":", linewidth=0.9)
        ax.axvline(eq, color="#2e7d32", linestyle=":", linewidth=0.9)

        for y, row in zip(y_pos, specs):
            if not np.isfinite(row["est"]):
                continue
            ax.errorbar(
                row["est"],
                y,
                xerr=[[row["est"] - row["ci_low"]], [row["ci_high"] - row["est"]]],
                fmt="o",
                color=color,
                ecolor=color,
                elinewidth=1.8,
                capsize=3.5,
                markersize=6,
            )
            ax.text(row["ci_high"] + 0.01, y, f"{row['est']:+.3f} (J={row['J']})", va="center", fontsize=8)

        ax.set_yticks(y_pos)
        ax.set_yticklabels([r["spec"] for r in specs], fontsize=8.5)
        ax.set_xlabel("Baseline-Adjusted ΔlnCVR (95% CI)")
        ax.set_title(title)
        ax.set_xlim(-0.30, 0.42)
        ax.grid(axis="x", alpha=0.2)

    fig.suptitle("Mini-Multiverse Sensitivity Analysis Across Pre-Specified Analytical Choices", fontsize=12.5, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "fig4_sensitivity_multiverse.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    with open(SUMMARY_JSON) as f:
        summary = json.load(f)
    make_fig1(summary)
    make_fig2(summary)
    make_fig3(summary)
    make_fig4(summary)
    print("Generated 4 figures in", FIGURES_DIR)


if __name__ == "__main__":
    main()
