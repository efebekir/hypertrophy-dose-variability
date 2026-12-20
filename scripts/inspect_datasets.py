"""Audit hypertrophy subsets of Pelland et al. (volume/frequency) and Robinson et al. (proximity to failure) OSF datasets."""

from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
PELLAND_XLSX = ROOT / "data/raw/pelland_volume/Extracted_Data.xlsx"
ROBINSON_XLSX = ROOT / "data/raw/robinson_ptf/V2.PTF.Data.xlsx"


def pct(n: int, total: int) -> str:
    return f"{n}/{total} ({100.0 * n / total:.1f}%)" if total else "0/0 (0.0%)"


def audit_pelland() -> None:
    df = pd.read_excel(PELLAND_XLSX, sheet_name="Data")
    hyp = df[df["outcome"] == "Hypertrophy"].copy()
    print("=" * 72)
    print("PELLAND ET AL. (Volume & Frequency) — Hypertrophy Subset")
    print("=" * 72)
    print(f"Total rows (all outcomes): {len(df)} | Hypertrophy rows: {len(hyp)}")
    print(f"Unique hypertrophy studies: {hyp['number'].nunique()}")
    print(f"Unique hypertrophy study-groups: {hyp.groupby(['number', 'group']).ngroups}")
    print(f"Study focus (`study.volume.frequency.both`):")
    for k, v in hyp["study.volume.frequency.both"].value_counts(dropna=False).items():
        n_st = hyp.loc[hyp["study.volume.frequency.both"] == k, "number"].nunique()
        print(f"  - {k}: {v} rows ({n_st} studies)")

    # Raw pre/post completeness (including SD recoverable from SE)
    has_pre_sd = hyp["pre.sd"].notna() | hyp["pre.se"].notna()
    has_post_sd = hyp["post.sd"].notna() | hyp["post.se"].notna()
    has_all_raw = hyp["n"].notna() & hyp["pre.mean"].notna() & hyp["post.mean"].notna() & has_pre_sd & has_post_sd
    print("\nRaw pre/post availability (Hypertrophy):")
    for col in ["n", "pre.mean", "post.mean", "pre.sd", "post.sd", "pre.se", "post.se", "delta.mean", "delta.sd"]:
        if col in hyp.columns:
            print(f"  {col:14s}: {pct(int(hyp[col].notna().sum()), len(hyp))}")
    print(f"  {'pre+post+SD/SE':14s}: {pct(int(has_all_raw.sum()), len(hyp))}")

    print("\nStudy design (`design`):")
    for k, v in hyp["design"].value_counts(dropna=False).items():
        n_st = hyp.loc[hyp["design"] == k, "number"].nunique()
        print(f"  - {k}: {v} rows ({n_st} studies)")

    print("\nTraining status (`train.status`):")
    for k, v in hyp["train.status"].value_counts(dropna=False).items():
        n_st = hyp.loc[hyp["train.status"] == k, "number"].nunique()
        print(f"  - {k}: {v} rows ({n_st} studies)")

    print("\nUpper vs Lower (`upper.lower`):")
    for k, v in hyp["upper.lower"].value_counts(dropna=False).items():
        print(f"  - {k}: {v} rows")

    print("\nWhole vs Fiber (`hyp.whole.or.fiber`):")
    for k, v in hyp["hyp.whole.or.fiber"].value_counts(dropna=False).items():
        print(f"  - {k}: {v} rows")

    print("\nTop 15 `measure` values:")
    for k, v in hyp["measure"].value_counts(dropna=False).head(15).items():
        print(f"  - {k}: {v}")

    print("\nExposure ranges (Hypertrophy):")
    for col in ["sets.week.fractional", "sets.week.direct", "sets.week.all", "frequency.fractional", "weeks"]:
        if col in hyp.columns:
            s = pd.to_numeric(hyp[col], errors="coerce")
            print(f"  {col:22s}: min={s.min():.1f}, median={s.median():.1f}, max={s.max():.1f}")


def audit_robinson() -> None:
    xl = pd.ExcelFile(ROBINSON_XLSX)
    df = pd.read_excel(ROBINSON_XLSX, sheet_name=xl.sheet_names[0])
    hyp = df[df["outcome"] == "Hypertrophy"].copy()
    print("\n" + "=" * 72)
    print(f"ROBINSON ET AL. (Proximity to Failure) — Hypertrophy Subset (Sheet: {xl.sheet_names[0]})")
    print("=" * 72)
    print(f"Total rows (all outcomes): {len(df)} | Hypertrophy rows: {len(hyp)}")
    print(f"Unique hypertrophy studies: {hyp['study'].nunique()}")
    print(f"Unique hypertrophy study-groups: {hyp.groupby(['study', 'group']).ngroups}")

    has_pre_sd = hyp["pre.sd"].notna() | hyp["pre.se"].notna()
    has_post_sd = hyp["post.sd"].notna() | hyp["post.se"].notna()
    has_all_raw = hyp["n"].notna() & hyp["pre.mean"].notna() & hyp["post.mean"].notna() & has_pre_sd & has_post_sd
    print("\nRaw pre/post availability (Hypertrophy):")
    for col in ["n", "pre.mean", "post.mean", "pre.sd", "post.sd", "pre.se", "post.se", "delta.mean", "delta.sd"]:
        if col in hyp.columns:
            print(f"  {col:14s}: {pct(int(hyp[col].notna().sum()), len(hyp))}")
    print(f"  {'pre+post+SD/SE':14s}: {pct(int(has_all_raw.sum()), len(hyp))}")

    print("\nStudy design (`within.between.design`):")
    for k, v in hyp["within.between.design"].value_counts(dropna=False).items():
        n_st = hyp.loc[hyp["within.between.design"] == k, "study"].nunique()
        print(f"  - {k}: {v} rows ({n_st} studies)")

    print("\nTraining status (`train.status`):")
    for k, v in hyp["train.status"].value_counts(dropna=False).items():
        n_st = hyp.loc[hyp["train.status"] == k, "study"].nunique()
        print(f"  - {k}: {v} rows ({n_st} studies)")

    print("\nTop 15 `measure` values:")
    for k, v in hyp["measure"].value_counts(dropna=False).head(15).items():
        print(f"  - {k}: {v}")

    # Find RIR / proximity-to-failure columns
    rir_cols = [c for c in hyp.columns if any(k in str(c).lower() for k in ["rir", "fail", "load", "sets.week", "weeks", "dur"])]
    print("\nExposure / RIR columns:")
    for col in rir_cols[:12]:
        s = pd.to_numeric(hyp[col], errors="coerce")
        if s.notna().sum() > 0:
            print(f"  {col:28s}: non-null={pct(int(s.notna().sum()), len(hyp))}, min={s.min():.2f}, med={s.median():.2f}, max={s.max():.2f}")
        else:
            print(f"  {col:28s}: categorical ({hyp[col].nunique()} unique)")


if __name__ == "__main__":
    audit_pelland()
    audit_robinson()
