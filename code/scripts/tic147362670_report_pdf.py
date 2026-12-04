"""Render reports/tic147362670/report.md with its three figures into report.pdf (local only).

A minimal Markdown-to-HTML conversion (headings, paragraphs, bullet and numbered lists with one nesting level, tables,
bold), then Chrome in headless mode prints the page to PDF with a throwaway profile in the scratch folder. No network.
    .venv/bin/python scripts/tic147362670_report_pdf.py <scratch folder>
"""
from __future__ import annotations

import argparse
import html
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

from pypdf import PdfReader, PdfWriter

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT.parent / "report"
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
FINAL_NAME = "Piarrette_TIC147362670_report_v1.0.pdf"
FIGS = [
    ("fig1_new_sectors.png", DIR / "fig1_new_sectors.png",
     "Figure 1. TESScut photometry at the ephemeris recorded before sectors 109-110 were opened: P = 9.25306495 d, "
     "T0 = 2217.876709 BTJD (distinct from the page-1 fit). Left, searched sectors; right, unused sectors. "
     "Grey points are individual measurements; dark points are bins. Shading shows the predicted 3.60-hour duration. "
     "Both depths use the central 70% of a 3.33-hour search window: 505 ± 61 ppm in searched-sector images "
     "(dashed line), 529 ± 92 ppm in new sectors."),
    ("fig2_periodograms_scrambles_secondary.png", DIR / "fig2_periodograms_scrambles_secondary.png",
     "Figure 2. (a-c) BLS periodograms over 0.5-30 days for searched-sector QLP, QLP plus TESScut 109-110, and uniform "
     "TESScut photometry of all six sectors. Qualifying peaks require at least three events and largest single-event "
     "S/N no more than 0.8 times combined S/N. (d) Qualifying maxima from 42 of 400 scrambled curves. The other 358 "
     "have none and are omitted. The dashed line in (c) is the 99th percentile of those 42 finite values. Additional "
     "raw peaks at 24.91 and 28.79 days exceed this line but fail the event rules. (e) Secondary scan outside the "
     "primary region at six durations, including boxes that fail the event rules. Its dashed line is the 99th "
     "percentile of the 284 qualifying secondary maxima shown in (f). The other 116 curves have no qualifying box "
     "and are omitted. Red lines in (d,f) mark the real qualifying results. All 400 curves remain in the exceedance "
     "counts: 0/400 for the primary and 16/400 for the secondary."),
    ("fig3_gaia_neighbour.png", DIR / "fig3_gaia_neighbour.png",
     "Figure 3. Timing sensitivity for the 27.8-arcsec neighbor (Gaia DR3 2947768237159283072). Both panels show "
     "the same 12 archived Gaia epochs selected within one original T14 of predicted center, not all 150 epochs. "
     "Blue marks the same three measurements discussed in the text (two overlap in panel a). Light shading shows T14; "
     "darker shading shows its central 70%, used for the fixed-ephemeris depth comparison. The main six-sector fit (a), "
     "original fit, 2.2-pixel fit and longer-duration 1.5-pixel mode place these three points in the core. The short "
     "1.5-pixel solution (b) has no saved core measurement, although one lies inside its full T14. The dashed line is "
     "an assumed 1.34% G-band eclipse. Errors retain the original factor-of-2 scaling. Low epochs outside this subset "
     "remain in the underlying 150-epoch analysis. This fixed-timing comparison is not a fresh full-data exclusion "
     "test or a complete variability plot."),
]


def inline(s: str) -> str:
    s = html.escape(s, quote=False)
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    return re.sub(r"\[([^\]]+)\]\((https://[^\s)]+)\)", r'<a href="\2">\1</a>', s)


def md_to_html(md: str) -> str:
    out, para, i = [], [], 0
    lines = md.splitlines()

    def flush():
        if para:
            out.append("<p>" + inline(" ".join(para)) + "</p>")
            para.clear()

    while i < len(lines):
        ln = lines[i]
        if not ln.strip():
            flush(); i += 1; continue
        if ln == "<!-- pagebreak -->":
            flush()
            out.append('<div class="pagebreak"></div>')
            i += 1
            continue
        if ln.startswith("#"):
            flush()
            level = len(ln) - len(ln.lstrip("#"))
            out.append(f"<h{level}>{inline(ln.lstrip('#').strip())}</h{level}>"); i += 1; continue
        if ln.lstrip().startswith("|"):
            flush()
            rows = []
            while i < len(lines) and lines[i].lstrip().startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                separator = any(cells) and all(re.fullmatch(r"-+", c) for c in cells if c)
                if not separator:
                    rows.append(cells)
                i += 1
            head, body = rows[0], rows[1:]
            th = "" if not any(head) else "<tr>" + "".join(f"<th>{inline(c)}</th>" for c in head) + "</tr>"
            tb = "".join("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in r) + "</tr>" for r in body)
            out.append(f"<table>{th}{tb}</table>"); continue
        m = re.match(r"^(\s*)(- |\d+\. )(.*)$", ln)
        if m:
            flush()
            ordered = m.group(2)[0].isdigit()
            tag = "ol" if ordered else "ul"
            items = []
            while i < len(lines):
                mm = re.match(r"^(\s*)(- |\d+\. )(.*)$", lines[i])
                if mm and len(mm.group(1)) == len(m.group(1)):
                    items.append([mm.group(3), []]); i += 1
                elif mm and len(mm.group(1)) > len(m.group(1)):
                    items[-1][1].append(mm.group(3)); i += 1
                elif lines[i].strip() and lines[i].startswith(" ") and items:
                    if items[-1][1]:
                        items[-1][1][-1] += " " + lines[i].strip()
                    else:
                        items[-1][0] += " " + lines[i].strip()
                    i += 1
                else:
                    break
            html_items = []
            for text, sub in items:
                subhtml = "<ul>" + "".join(f"<li>{inline(x)}</li>" for x in sub) + "</ul>" if sub else ""
                html_items.append(f"<li>{inline(text)}{subhtml}</li>")
            out.append(f"<{tag}>" + "".join(html_items) + f"</{tag}>"); continue
        para.append(ln.strip()); i += 1
    flush()
    return "\n".join(out)


def main():
    parser = argparse.ArgumentParser(description="Render the public report from Markdown and saved figures")
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--report-dir", type=Path, default=DIR)
    parser.add_argument("--chrome", default=os.environ.get("CHROME_BIN"))
    args = parser.parse_args()
    global CHROME
    report_dir = args.report_dir.resolve()
    scratch = args.scratch.resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    CHROME = args.chrome or shutil.which("google-chrome") or shutil.which("chromium") or shutil.which("chrome") or CHROME
    if not Path(CHROME).exists():
        raise SystemExit("Chrome/Chromium is required. Set CHROME_BIN or use --chrome.")
    main_md, notes_md = (report_dir / "report.md").read_text().split("## Processing notes", 1)
    summary_md, source_md = main_md.split("## Source checks and remaining uncertainty", 1)
    body = md_to_html(summary_md)
    sources = md_to_html("## Source checks and remaining uncertainty" + source_md)
    notes = md_to_html("## Processing notes" + notes_md)
    figs = []
    for name, src, cap in FIGS:
        if not (report_dir / name).is_file():
            raise FileNotFoundError(report_dir / name)
        figs.append(f'<figure><img src="{name}"><figcaption>{html.escape(cap, quote=False)}</figcaption></figure>')
    css = ("body{font-family:Helvetica,Arial,sans-serif;font-size:8.8pt;line-height:1.22;margin:0;color:#171717}"
           "h1{font-size:14pt;margin:0 0 6pt}h2{font-size:11.5pt;margin:10pt 0 4pt;break-after:avoid}p{margin:4pt 0;widows:3;orphans:3}"
           "ul,ol{margin:3pt 0 3pt 16pt;padding-left:6pt}li{margin:2pt 0}"
           "table{border-collapse:collapse;margin:5pt 0;font-size:8.4pt;break-inside:avoid}td,th{border:1px solid #bbb;padding:2pt 5pt;"
           "text-align:left;vertical-align:top}figure{margin:8pt 0;page-break-inside:avoid}img{width:100%}"
           "th{background:#f0f3f5}figcaption{font-size:8pt;color:#333;margin-top:4pt}a{color:#245c8d;text-decoration:underline}"
           ".pagebreak{break-before:page}.notes{font-size:8.4pt;line-height:1.20}"
           "@page{size:A4;margin:14mm 15mm 18mm;@bottom-right{content:counter(page) ' / ' counter(pages);font-size:8pt;color:#666}}")
    pages = (body + figs[0] + '<div class="pagebreak"></div>' + figs[1]
             + '<div class="pagebreak"></div>' + sources + figs[2]
             + '<div class="pagebreak"></div><div class="notes">' + notes + '</div>')
    page = ("<!doctype html><html><head><meta charset='utf-8'>"
            "<title>TIC 147362670: transit-like signal and vetting summary</title>"
            f"<style>{css}</style></head><body>{pages}</body></html>")
    (report_dir / "report.html").write_text(page)
    prof = scratch / "chrome-pdf-profile"
    prof.mkdir(parents=True, exist_ok=True)
    pdf = scratch / "report-chrome.pdf"
    subprocess.run([CHROME, "--headless", "--disable-gpu", "--no-pdf-header-footer", f"--user-data-dir={prof}",
                    f"--print-to-pdf={pdf}", (report_dir / "report.html").as_uri()], check=True, capture_output=True, timeout=120)
    reader = PdfReader(pdf)
    if len(reader.pages) != 4:
        raise RuntimeError(f"Expected four pages; got {len(reader.pages)}. Inspect {pdf} before delivery.")
    writer = PdfWriter()
    writer.clone_document_from_reader(reader)
    writer.add_metadata({"/Title": "TIC 147362670: a 9.25-day transit-like signal and vetting summary",
                         "/Author": "Gauthier Piarrette",
                         "/Subject": "Candidate vetting summary with conditional source constraints and timing limitations"})
    final = report_dir / FINAL_NAME
    with final.open("wb") as stream:
        writer.write(stream)

    print("wrote", final.name, final.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
