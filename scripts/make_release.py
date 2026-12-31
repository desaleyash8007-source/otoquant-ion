#!/usr/bin/env python3
# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Make the files to upload: source archive, PDFs, Zenodo metadata and SHA256SUMS, in release/bundle/.

    python scripts/make_release.py                              from the current commit; the licence stays a draft
    python scripts/make_release.py --doi 10.5281/zenodo.NNNNNNN  fill in a reserved DOI and drop the draft marks

With --doi the edits are committed on a new branch release/VERSION-doi, and everything is built from that commit.
Nothing is uploaded or pushed. Needs git and what scripts/build_pdf.py needs.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import pathlib
import re
import subprocess
import sys
import tarfile
import tomllib

ROOT = pathlib.Path(__file__).resolve().parent.parent
VERSION = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
CREDIT = "Uses OtoQuant Ion by Yash Desale, OtoQuant Labs"
DESCRIPTION = (
    "<p>OtoQuant Ion is a simulator for trapped-ion quantum computer noise on Clifford circuits, written in Rust and "
    "used from Python. It samples measurement records with gate emission, leakage, crosstalk and memory errors, "
    "following the Quantinuum-style noise model of PECOS.</p><p>Speed, one thread, nine circuits, timed by us on two "
    "laptops: 1.2 to 2 times the sampling rate of qliff on Pauli noise, 1.3 to 2.5 times that of Ellis on leakage "
    "(five circuits), and 4.8 to 11 times that of the measurement sampler of Stim built from source. The rules fixed "
    "before the race, the raw timings and a script that recomputes every ratio are included.</p><p>"
    "The record includes a technical note and a simulation study of leakage in surface codes of distance 3 to 11. The study is a demonstration inside one noise model: a "
    "skipped gate does not damage the partner, there is no seepage, it is not a prediction for any machine, and "
    "nothing was compared with a real device."
    "</p><p>The source is available under the OtoQuant Source Licence 1.0, which is not an open source licence. It "
    "requires the credit line &quot;%s&quot; and does not allow training AI models on the code. Parts from other "
    "projects keep their own licences, see NOTICE.</p><p>OtoQuant Labs: "
    '<a href="https://www.otoquant.com">www.otoquant.com</a></p>' % CREDIT
)


def git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True, encoding="utf-8").stdout.strip()


def python(*args: str) -> None:
    subprocess.run([sys.executable, "-B", *args], cwd=ROOT, check=True)


def replace(name: str, old: str, new: str) -> None:
    path = ROOT / name
    text = path.read_text(encoding="utf-8")
    if text.count(old) != 1:
        raise SystemExit("%s: expected exactly one %r, found %d" % (name, old, text.count(old)))
    path.write_text(text.replace(old, new), encoding="utf-8", newline="\n")


def fill_doi(doi: str, date: str) -> None:
    url = "https://doi.org/" + doi
    branch = "release/%s-doi" % VERSION
    if git("branch", "--list", branch):
        raise SystemExit("branch %s exists already" % branch)
    git("switch", "-c", branch)
    replace("LICENSE", "DRAFT of 26 December 2026. Not in force until this line is removed.\n", "")
    replace("LICENSE", "[LINK: add the Zenodo DOI before release]", url)
    replace(
        "CITATION.cff",
        "version: %s\n" % VERSION,
        "version: %s\ndoi: %s\ndate-released: %s\nlicense-url: %s\n" % (VERSION, doi, date, url),
    )
    replace("README.md", "*%s*." % CREDIT, "*%s, %s*." % (CREDIT, url))
    replace("README.md", "**A fast simulator", "DOI: [%s](%s)\n\n**A fast simulator" % (doi, url))
    replace(
        "docs/NOTE.md",
        "Draft technical note, 26 December 2026. DOI: not assigned yet.",
        "Technical note, 26 December 2026. DOI: [%s](%s)." % (doi, url),
    )
    python("scripts/leakage_report.py")
    git("add", "LICENSE", "CITATION.cff", "README.md", "docs/NOTE.md", "docs/LEAKAGE-STUDY.md")
    git("commit", "-m", "Release %s: DOI %s, licence no longer a draft" % (VERSION, doi))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--doi", help="a DOI reserved on Zenodo, such as 10.5281/zenodo.1234567")
    parser.add_argument("--date", default=datetime.date.today().isoformat(), help="release date (default: today)")
    args = parser.parse_args(argv)
    if git("status", "--porcelain"):
        raise SystemExit("commit or remove the changes first: the archive is made from a commit")
    if args.doi:
        if not re.fullmatch(r"10\.\d{4,9}/[A-Za-z0-9._\-]+", args.doi):
            raise SystemExit("not a DOI: " + args.doi)
        datetime.date.fromisoformat(args.date)
        fill_doi(args.doi, args.date)
    python("scripts/leakage_report.py", "--check")

    out = ROOT / "release" / "bundle"
    out.mkdir(parents=True, exist_ok=True)
    for old in out.iterdir():
        if old.is_file():
            old.unlink()
    name = "otoquant-ion-%s" % VERSION
    source = out / (name + "-source.tar.gz")
    git("-c", "core.autocrlf=false", "archive", "--format=tar.gz", "--prefix=%s/" % name, "-o", str(source), "HEAD")
    python("scripts/build_pdf.py", "--out", str(out))

    metadata = {
        "title": "OtoQuant Ion %s: a trapped-ion noise simulator, with a leakage study" % VERSION,
        "resource_type": {"id": "software"},
        "creators": [
            {
                "person_or_org": {
                    "type": "personal",
                    "given_name": "Yash",
                    "family_name": "Desale",
                    "name": "Desale, Yash",
                },
                "affiliations": [{"name": "OtoQuant Labs"}],
            }
        ],
        "version": VERSION,
        "publication_date": args.date,
        "description": DESCRIPTION,
        "rights": [
            {
                "title": {"en": "OtoQuant Source Licence 1.0"},
                "description": {
                    "en": "Custom source-available licence, not open source. Credit required; "
                    "training AI models on the code is not allowed. Full text in the LICENSE "
                    "file of the source archive."
                },
            }
        ],
        "subjects": [
            {"subject": s} for s in ("quantum error correction", "trapped ions", "leakage", "stabilizer simulation")
        ],
    }
    record = {"metadata": metadata}
    (out / "zenodo-metadata.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8", newline="\n")

    files = sorted(p for p in out.iterdir() if p.is_file() and p.name not in ("SHA256SUMS", "zenodo-metadata.json"))
    (out / "SHA256SUMS").write_text(
        "".join("%s  %s\n" % (hashlib.sha256(p.read_bytes()).hexdigest(), p.name) for p in files),
        encoding="utf-8",
        newline="\n",
    )
    with tarfile.open(source) as tar:
        count = sum(m.isfile() for m in tar.getmembers())
    print(
        "\n%s: %d files in the source archive, made from commit %s"
        % (out.relative_to(ROOT).as_posix(), count, git("rev-parse", "--short", "HEAD"))
    )
    for p in files:
        print("  " + p.name)
    print("  SHA256SUMS\n  zenodo-metadata.json (text for the form, not for upload)")
    if not args.doi:
        print("No --doi: LICENSE and the documents still say draft. Do not publish these files.")
    else:
        print("Build any wheel or sdist from this commit; ones built earlier still carry the draft licence.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
