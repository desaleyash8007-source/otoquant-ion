#!/usr/bin/env python3
# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Make PDFs of docs/LEAKAGE-STUDY.md and docs/NOTE.md with an installed Chrome or Edge.

    python -m venv .venv && .venv/bin/pip install markdown     # once
    python scripts/build_pdf.py [--out release/pdf]

The BROWSER environment variable names another Chromium-based browser.
"""

from __future__ import annotations

import argparse
import base64
import os
import pathlib
import re
import shutil
import subprocess
import tempfile

import markdown

ROOT = pathlib.Path(__file__).resolve().parent.parent
DOCS = {"LEAKAGE-STUDY": "OtoQuant Ion leakage study", "NOTE": "OtoQuant Ion technical note"}
CSS = """
@page {
  size: A4; margin: 17mm 15mm 18mm 15mm;
  @bottom-left { content: "OtoQuant Labs"; font: 8pt sans-serif; color: #5E1F2C; }
  @bottom-center { content: counter(page) " / " counter(pages); font: 8pt sans-serif; }
  @bottom-right { content: "www.otoquant.com"; font: 8pt sans-serif; color: #5E1F2C; }
}
.watermark { position: fixed; top: 50%; left: 50%; width: 120mm; height: 120mm; margin: -60mm 0 0 -60mm; opacity: 0.045; z-index: -1; }
.brand { display: flex; align-items: center; gap: 8pt; padding-bottom: 7pt; margin-bottom: 11pt; border-bottom: 0.7pt solid #5E1F2C; }
.brand svg { width: 34pt; height: 34pt; }
.brand b { font-size: 13pt; font-weight: 600; color: #0F1115; }
.brand a { margin-left: auto; color: #5E1F2C; font-size: 9pt; }
body { font: 10pt/1.42 "Segoe UI", "DejaVu Sans", Arial, sans-serif; color: #1a1a1a; margin: 0; }
h1 { font-size: 17pt; line-height: 1.25; margin: 0 0 6pt; }
h2 { font-size: 13pt; margin: 14pt 0 5pt; break-after: avoid; }
h3 { font-size: 11pt; margin: 10pt 0 4pt; break-after: avoid; }
p, ul, ol { margin: 0 0 6pt; }
table { border-collapse: collapse; width: 100%; margin: 4pt 0 8pt; font-size: 7.8pt; break-inside: avoid; break-before: avoid; }
th, td { border: 0.5pt solid #bbb; padding: 2pt 4pt; text-align: left; vertical-align: top; }
th { background: #eee; }
tr { break-inside: avoid; }
thead { display: table-header-group; }
img { max-width: 100%; max-height: 92mm; display: block; margin: 6pt auto 2pt; break-inside: avoid; }
code { font-family: Consolas, "DejaVu Sans Mono", monospace; font-size: 0.92em; }
pre { background: #f3f3f3; padding: 6pt; break-inside: avoid; white-space: pre-wrap; }
a { color: #14448f; text-decoration: none; }
"""


def browser() -> str:
    found = [os.environ.get("BROWSER")]
    for base in (os.environ.get("ProgramFiles"), os.environ.get("ProgramFiles(x86)")):
        if base:
            found += [base + r"\Google\Chrome\Application\chrome.exe", base + r"\Microsoft\Edge\Application\msedge.exe"]
    found.append("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
    found += [shutil.which(n) for n in ("google-chrome", "chromium", "chromium-browser", "microsoft-edge")]
    for f in found:
        if f and pathlib.Path(f).is_file():
            return f
    raise SystemExit("no Chrome or Edge found; set BROWSER")


def page(name: str) -> str:
    docs = ROOT / "docs"
    body = markdown.markdown((docs / (name + ".md")).read_text(encoding="utf-8"), extensions=["tables", "fenced_code"])

    def image(m):  # the SVG goes into the page itself, so it stays sharp and no file path is kept
        data = base64.b64encode((docs / m.group(1)).with_suffix(".svg").read_bytes()).decode()
        return 'src="data:image/svg+xml;base64,%s"' % data

    body = re.sub(r'src="(?!data:)([^"]+)"', image, body)
    # links to other files of the source tree would become links to this machine: keep the words only
    body = re.sub(r'<a href="(?!https?://)[^"]*">(.*?)</a>', r"\1", body, flags=re.S)
    mark = (docs / "brand" / "mark.svg").read_text(encoding="utf-8")
    header = (
        '<div class="watermark" aria-hidden="true">%s</div><div class="brand">%s<b>OtoQuant Labs</b>'
        '<a href="https://www.otoquant.com">www.otoquant.com</a></div>'
        % (mark.replace('width="256" height="256"', ""), mark)
    )
    return (
        '<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="author" content="Yash Desale, OtoQuant Labs"><title>%s</title><style>%s</style></head>'
        "<body>%s%s</body></html>" % (DOCS[name], CSS, header, body)
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=str(ROOT / "release" / "pdf"))
    out = pathlib.Path(parser.parse_args(argv).out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    exe = browser()
    for name in DOCS:
        pdf = out / ("otoquant-ion-%s.pdf" % name.lower())
        pdf.unlink(missing_ok=True)
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            html = pathlib.Path(tmp) / (name + ".html")
            html.write_text(page(name), encoding="utf-8")
            subprocess.run(
                [
                    exe,
                    "--headless=new",
                    "--disable-gpu",
                    "--no-pdf-header-footer",
                    "--no-first-run",
                    "--user-data-dir=" + str(pathlib.Path(tmp) / "profile"),
                    "--print-to-pdf=" + str(pdf),
                    html.as_uri(),
                ],
                check=True,
                capture_output=True,
                timeout=180,
            )
        if not pdf.is_file() or pdf.stat().st_size < 10_000:
            raise SystemExit("the browser wrote no PDF for " + name)
        print("wrote %s (%d bytes)" % (pdf.name, pdf.stat().st_size))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
