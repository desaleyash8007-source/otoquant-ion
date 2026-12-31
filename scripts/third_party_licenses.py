#!/usr/bin/env python3
# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Write LICENSES/THIRD-PARTY-RUST.txt: the licence files of every Rust crate the compiled module is built from.

    python scripts/third_party_licenses.py          rewrite the file
    python scripts/third_party_licenses.py --check  fail if it is out of date

Needs cargo and the crates of Cargo.lock (cargo fetch).
"""

from __future__ import annotations

import json
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "LICENSES" / "THIRD-PARTY-RUST.txt"
TARGETS = (
    "x86_64-pc-windows-msvc",
    "x86_64-unknown-linux-gnu",
    "aarch64-unknown-linux-gnu",
    "x86_64-apple-darwin",
    "aarch64-apple-darwin",
)
NAMES = ("license", "licence", "copying", "copyright", "notice", "unlicense")


def cargo(*args: str) -> str:
    return subprocess.run(["cargo", *args], cwd=ROOT, check=True, capture_output=True, encoding="utf-8").stdout


def linked() -> set[tuple[str, str]]:
    """(name, version) of every crate reached through normal dependencies on the platforms in TARGETS."""
    found = set()
    for target in TARGETS:
        tree = cargo(
            "tree",
            "--locked",
            "-p",
            "otoquant-ion-python",
            "-e",
            "normal",
            "--target",
            target,
            "--prefix",
            "none",
            "-f",
            "{p}",
        )
        for line in tree.splitlines():
            parts = line.split()
            if len(parts) >= 2 and not parts[0].startswith("otoquant-"):
                found.add((parts[0], parts[1].lstrip("v")))
    return found


def render() -> str:
    packages = {
        (p["name"], p["version"]): p
        for p in json.loads(cargo("metadata", "--locked", "--format-version", "1"))["packages"]
    }
    out = [
        "Licences of the Rust crates that OtoQuant Ion's compiled module is built from.",
        "Written by scripts/third_party_licenses.py from Cargo.lock. Covers Windows, Linux and macOS builds; crates used",
        "only while compiling are listed too. Each crate keeps its own licence. The Rust standard library is also",
        "part of the module: (c) The Rust Project Contributors, MIT OR Apache-2.0.",
        "",
    ]
    texts: dict[str, list[str]] = {}
    for name, version in sorted(linked()):
        p = packages[name, version]
        folder = pathlib.Path(p["manifest_path"]).parent
        files = sorted(f for f in folder.iterdir() if f.is_file() and f.name.lower().startswith(NAMES))
        if not files:
            raise SystemExit("no licence file in %s %s" % (name, version))
        out.append("%s %s: %s; %s" % (name, version, p["license"], p.get("repository") or "no repository given"))
        for f in files:
            body = "\n".join(line.rstrip() for line in f.read_text(encoding="utf-8").splitlines()).strip()
            texts.setdefault(body, []).append("%s %s (%s)" % (name, version, f.name))
    for body, users in texts.items():
        out += ["", "=" * 100, "For: " + ", ".join(users), "=" * 100, "", body]
    return "\n".join(out) + "\n"


def main() -> int:
    new = render()
    if "--check" in sys.argv[1:]:
        same = OUT.is_file() and OUT.read_text(encoding="utf-8") == new
        print("third-party licences: " + ("up to date" if same else "OUT OF DATE"))
        return 0 if same else 1
    OUT.write_text(new, encoding="utf-8", newline="\n")
    print("wrote %s, %d bytes" % (OUT.relative_to(ROOT).as_posix(), len(new.encode())))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
