"""Fetch raw OSF datasets and original R scripts for Pelland et al. (2025) and Robinson et al. (2024)."""

from pathlib import Path
import urllib.request

ROOT = Path(__file__).resolve().parent.parent

FILES = {
    # Pelland et al. (2025), Sports Medicine — https://osf.io/6z3xu/
    "data/raw/pelland_volume/Extracted_Data.xlsx": "https://osf.io/download/86g9r/",
    "data/raw/pelland_volume/1.Setup.R": "https://osf.io/download/2epx9/",
    "data/raw/pelland_volume/5.Sets.Week.Fractional.R": "https://osf.io/download/myuve/",
    "data/raw/pelland_volume/0.Functions.R": "https://osf.io/download/pgaxt/",
    "data/raw/pelland_volume/Control.Group.Steele.2023.R": "https://osf.io/download/h4qzr/",
    # Robinson et al. (2024), Sports Medicine — https://osf.io/7knsj/
    "data/raw/robinson_ptf/V2.PTF.Data.xlsx": "https://osf.io/download/wpx92/",
    "data/raw/robinson_ptf/V2.Analysis.Script.R": "https://osf.io/download/wta8d/",
}


def main() -> None:
    for rel_path, url in FILES.items():
        dest = ROOT / rel_path
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists():
            print(f"[skip] {rel_path} (already exists)")
            continue
        print(f"[fetch] {rel_path} <- {url}")
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=30) as resp, open(dest, "wb") as f:
            f.write(resp.read())
    print("Done.")


if __name__ == "__main__":
    main()
