"""Build docs/manuscript.pdf from docs/manuscript.md."""

from __future__ import annotations

import html
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MD_PATH = ROOT / "docs/manuscript.md"
HTML_PATH = ROOT / "docs/.manuscript_build.html"
PDF_PATH = ROOT / "docs/manuscript.pdf"
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

CSS = """
@page { size: letter; margin: 0.72in 0.85in; }
body {
  font-family: Georgia, "Times New Roman", serif;
  font-size: 10pt;
  line-height: 1.42;
  color: #1a1a1a;
  max-width: 6.8in;
  margin: 0 auto;
}
h1 { font-size: 16pt; line-height: 1.25; margin: 0 0 8pt 0; color: #111; }
h2 { font-size: 12.5pt; margin: 16pt 0 6pt 0; padding-bottom: 2pt; border-bottom: 1px solid #ccc; color: #111; page-break-after: avoid; }
h3 { font-size: 11pt; margin: 12pt 0 4pt 0; color: #222; page-break-after: avoid; }
p { margin: 0 0 8pt 0; text-align: left; }
ul { margin: 4pt 0 10pt 0; padding-left: 18pt; }
li { margin-bottom: 4pt; }
code { font-family: "Menlo", "Consolas", monospace; font-size: 9pt; background: #f4f4f4; padding: 1pt 3pt; border-radius: 2pt; }
hr { border: none; border-top: 1px solid #ddd; margin: 12pt 0; }
table { width: 100%; border-collapse: collapse; margin: 2pt 0 10pt 0; font-size: 8.25pt; line-height: 1.3; break-inside: avoid; }
th, td { border-top: 1px solid #bbb; border-bottom: 1px solid #ddd; padding: 3pt 5pt; text-align: left; vertical-align: top; }
th { background: #f6f6f6; font-weight: bold; border-top: 1.5px solid #333; border-bottom: 1.2px solid #333; }
.table-block { break-inside: avoid; page-break-inside: avoid; margin: 10pt 0; }
.table-block .caption { margin: 0 0 4pt 0; }
.table-block table { margin: 0; }
figure { margin: 12pt 0; text-align: center; break-inside: avoid; }
figure img { max-width: 100%; max-height: 4.6in; height: auto; border: 1px solid #eee; }
figcaption { font-size: 9pt; color: #333; margin-top: 4pt; text-align: left; font-style: italic; }
.caption { font-size: 9pt; color: #333; margin: 12pt 0 4pt 0; font-style: italic; page-break-after: avoid; }
.eq { margin: 5pt 0 6pt 20pt; padding: 0; font-size: 9.75pt; }
.eq-row { display: flex; justify-content: space-between; align-items: baseline; margin: 5pt 0 6pt 20pt; font-size: 9.75pt; break-inside: avoid; }
.eq-num { margin-left: 12pt; color: #333; white-space: nowrap; font-size: 9.2pt; }
.refs li { font-size: 9pt; line-height: 1.4; margin-bottom: 5pt; padding-left: 14pt; text-indent: -14pt; list-style: none; }
.refs { padding-left: 0; }
"""


STAT_SUBS = [
    ("lnRR_paired", "lnRR<sub>paired</sub>"),
    ("lnVR_paired", "lnVR<sub>paired</sub>"),
    ("SD_Δ,low", "SD<sub>Δ,low</sub>"),
    ("mean_pre", "mean<sub>pre</sub>"),
    ("<em>n</em>_valid", "<em>n</em><sub>valid</sub>"),
    ("n_valid", "<em>n</em><sub>valid</sub>"),
    ("<em>r</em>_emp", "<em>r</em><sub>emp</sub>"),
    ("r_emp", "<em>r</em><sub>emp</sub>"),
    ("<em>r</em>_i", "<em>r</em><sub>i</sub>"),
    ("<em>v</em>_hi,a", "<em>v</em><sub>hi,a</sub>"),
    ("<em>v</em>_hi,b", "<em>v</em><sub>hi,b</sub>"),
    ("<em>v</em>_lo,a", "<em>v</em><sub>lo,a</sub>"),
    ("<em>v</em>_lo,b", "<em>v</em><sub>lo,b</sub>"),
    ("<em>v</em>_hi", "<em>v</em><sub>hi</sub>"),
    ("<em>v</em>_lo", "<em>v</em><sub>lo</sub>"),
    ("hi_a", "hi<sub>a</sub>"),
    ("hi_b", "hi<sub>b</sub>"),
    ("lo_a", "lo<sub>a</sub>"),
    ("lo_b", "lo<sub>b</sub>"),
    ("<em>c</em>_m", "<em>c</em><sub>m</sub>"),
    ("<strong>A</strong>_j", "<strong>A</strong><sub>j</sub>"),
    ("<strong>U</strong>_jᵀ", "<strong>U</strong><sub>j</sub><sup>T</sup>"),
    ("<strong>U</strong>_j", "<strong>U</strong><sub>j</sub>"),
    ("<strong>P</strong>_jj", "<strong>P</strong><sub>jj</sub>"),
    ("⁺⁽⁻¹/²⁾", "<sup>+(−1/2)</sup>"),
    ("lnCVR_paired", "lnCVR<sub>paired</sub>"),
    ("lnVR_post", "lnVR<sub>post</sub>"),
    ("lnCVR_post", "lnCVR<sub>post</sub>"),
    ("lnVR_pre", "lnVR<sub>pre</sub>"),
    ("lnCVR_pre", "lnCVR<sub>pre</sub>"),
    ("lnVR_Δ", "lnVR<sub>Δ</sub>"),
    ("<strong>S</strong>_post", "<strong>S</strong><sub>post</sub>"),
    ("S_post", "<strong>S</strong><sub>post</sub>"),
    ("<em>J</em>_lab", "<em>J</em><sub>lab</sub>"),
    ("J_lab", "<em>J</em><sub>lab</sub>"),
    ("<em>X</em>_pre", "<em>X</em><sub>pre</sub>"),
    ("X_pre", "<em>X</em><sub>pre</sub>"),
    ("SD_IR,high²", "SD<sub>IR,high</sub>²"),
    ("SD_IR,low²", "SD<sub>IR,low</sub>²"),
    ("SD_IR,max", "SD<sub>IR,max</sub>"),
    ("SD_IR", "SD<sub>IR</sub>"),
    ("SD_Δ²", "SD<sub>Δ</sub>²"),
    ("CV_pre", "CV<sub>pre</sub>"),
    ("<em>r</em>_limb", "<em>r</em><sub>limb</sub>"),
    ("r_limb", "<em>r</em><sub>limb</sub>"),
    ("ρ_var", "ρ<sub>var</sub>"),
    ("dose_high", "dose<sub>high</sub>"),
    ("dose_low", "dose<sub>low</sub>"),
    ("β_lnMean", "β<sub>lnMean</sub>"),
    ("β_dose", "β<sub>dose</sub>"),
    ("τ_total", "τ<sub>total</sub>"),
    ("τ²_lab", "τ²<sub>lab</sub>"),
    ("τ²_study", "τ²<sub>study</sub>"),
    ("τ²_within", "τ²<sub>within</sub>"),
    ("β_pre", "β<sub>pre</sub>"),
    ("<em>r</em>_eff", "<em>r</em><sub>eff</sub>"),
    ("r_eff", "<em>r</em><sub>eff</sub>"),
    ("<em>s</em>_Δ,1", "<em>s</em><sub>Δ,1</sub>"),
    ("<em>s</em>_Δ,2", "<em>s</em><sub>Δ,2</sub>"),
    ("<em>s</em>₁,post", "<em>s</em><sub>1,post</sub>"),
    ("<em>s</em>₂,post", "<em>s</em><sub>2,post</sub>"),
    ("<em>s</em>₁,pre", "<em>s</em><sub>1,pre</sub>"),
    ("<em>s</em>₂,pre", "<em>s</em><sub>2,pre</sub>"),
    ("s₁,post", "s<sub>1,post</sub>"),
    ("s₂,post", "s<sub>2,post</sub>"),
    ("s₁,pre", "s<sub>1,pre</sub>"),
    ("s₂,pre", "s<sub>2,pre</sub>"),
    ("CV₁,post", "CV<sub>1,post</sub>"),
    ("CV₂,post", "CV<sub>2,post</sub>"),
    ("CV₁,pre", "CV<sub>1,pre</sub>"),
    ("CV₂,pre", "CV<sub>2,pre</sub>"),
    ("mean₁,post", "mean<sub>1,post</sub>"),
    ("mean₂,post", "mean<sub>2,post</sub>"),
    ("mean₁,pre", "mean<sub>1,pre</sub>"),
    ("mean₂,pre", "mean<sub>2,pre</sub>"),
]


def _apply_stat_subs(segment: str) -> str:
    for old, new in STAT_SUBS:
        segment = segment.replace(old, new)
    return segment


def inline_fmt(text: str) -> str:
    s = html.escape(text)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    s = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", s)
    s = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", s)
    # Apply statistical subscripts only outside <code>...</code> spans
    parts = re.split(r"(<code>.*?</code>)", s)
    return "".join(p if p.startswith("<code>") else _apply_stat_subs(p) for p in parts)


def md_to_html(md_text: str) -> str:
    lines = md_text.splitlines()
    out: list[str] = []
    i = 0
    in_refs = False

    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        if not stripped:
            i += 1
            continue

        if stripped == "---":
            out.append("<hr>")
            i += 1
            continue

        # Headings
        m = re.match(r"^(#{1,3})\s+(.*)$", stripped)
        if m:
            lvl = len(m.group(1))
            title = m.group(2)
            in_refs = title.strip().lower() == "references"
            out.append(f"<h{lvl}>{inline_fmt(title)}</h{lvl}>")
            i += 1
            continue

        # Image + optional caption on next line
        m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", stripped)
        if m_img:
            alt, rel = m_img.group(1), m_img.group(2)
            img_path = (MD_PATH.parent / rel).resolve()
            cap = ""
            if i + 1 < len(lines) and lines[i + 1].strip().startswith("*Figure"):
                cap = lines[i + 1].strip().strip("*")
                i += 1
            out.append(f'<figure><img src="file://{img_path}" alt="{html.escape(alt)}"><figcaption>{inline_fmt(cap)}</figcaption></figure>')
            i += 1
            continue

        # Markdown table
        if stripped.startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("|"):
            headers = [c.strip() for c in stripped.strip("|").split("|")]
            i += 2  # skip separator
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            tbl = ["<table><thead><tr>"]
            for h in headers:
                tbl.append(f"<th>{inline_fmt(h)}</th>")
            tbl.append("</tr></thead><tbody>")
            for r in rows:
                tbl.append("<tr>" + "".join(f"<td>{inline_fmt(c)}</td>" for c in r) + "</tr>")
            tbl.append("</tbody></table>")
            tbl_html = "".join(tbl)
            if out and out[-1].startswith('<p class="caption">'):
                cap_html = out.pop()
                out.append(f'<div class="table-block">{cap_html}{tbl_html}</div>')
            else:
                out.append(tbl_html)
            continue

        # Display equation (prefixed with "> "), optionally ending with "(1)".."(9)"
        if stripped.startswith("> "):
            eq_txt = stripped[2:].strip()
            m_eq = re.match(r"^(.*?)\s+\((\d+)\)$", eq_txt)
            if m_eq:
                out.append(f'<div class="eq-row"><span>{inline_fmt(m_eq.group(1))}</span><span class="eq-num">({m_eq.group(2)})</span></div>')
            else:
                out.append(f'<p class="eq">{inline_fmt(eq_txt)}</p>')
            i += 1
            continue

        # Unordered list
        if stripped.startswith("- "):
            cls = ' class="refs"' if in_refs else ""
            items = []
            while i < len(lines) and lines[i].strip().startswith("- "):
                items.append(f"<li>{inline_fmt(lines[i].strip()[2:])}</li>")
                i += 1
            out.append(f"<ul{cls}>" + "".join(items) + "</ul>")
            continue

        # Paragraph (collect consecutive non-empty plain lines; preserve trailing 2-space <br>)
        raw_lines = [line.rstrip("\r\n")]
        i += 1
        while i < len(lines):
            nxt = lines[i].strip()
            if not nxt or nxt.startswith(("#", "|", "- ", "> ", "![", "---")):
                break
            raw_lines.append(lines[i].rstrip("\r\n"))
            i += 1
        parts = []
        for idx_l, rl in enumerate(raw_lines):
            if rl.endswith("  ") and idx_l < len(raw_lines) - 1:
                parts.append(inline_fmt(rl.strip()) + "<br>")
            else:
                parts.append(inline_fmt(rl.strip()) + (" " if idx_l < len(raw_lines) - 1 else ""))
        para_html = "".join(parts)
        raw_joined = " ".join(rl.strip() for rl in raw_lines)
        if raw_joined.startswith("*Table ") and raw_joined.endswith("*"):
            out.append(f'<p class="caption">{inline_fmt(raw_joined.strip("*"))}</p>')
        else:
            out.append(f"<p>{para_html}</p>")

    return f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{CSS}</style></head><body>{''.join(out)}</body></html>"


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    HTML_PATH.write_text(md_to_html(md_text), encoding="utf-8")
    cmd = [
        CHROME,
        "--headless=new",
        "--disable-gpu",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}",
        f"file://{HTML_PATH.resolve()}",
    ]
    subprocess.run(cmd, check=True)
    HTML_PATH.unlink(missing_ok=True)
    print(f"Built {PDF_PATH} ({PDF_PATH.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
