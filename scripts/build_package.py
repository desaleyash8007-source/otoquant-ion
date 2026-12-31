#!/usr/bin/env python3
# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Build the wheel and/or sdist with host paths remapped out of the artifacts.

The remap flags are passed to every rustc invocation through Cargo's
CARGO_ENCODED_RUSTFLAGS variable.  They cover the workspace, Cargo's registry,
the Rust toolchain and the user's home directory, so the same script works on
Windows and on Linux without hard-coding a user name.
"""

from __future__ import annotations

import argparse
import base64
import hashlib
import os
import re
import shlex
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent


def _path_variants(path: Path) -> list[str]:
    text = str(path)
    values = {text, text.replace("\\", "/"), text.replace("/", "\\")}
    if len(text) >= 3 and text[1] == ":":
        drive = text[0]
        for case in {drive.lower(), drive.upper()}:
            rest = text[1:]
            values.add(case + rest)
            values.add((case + rest).replace("\\", "/"))
            values.add((case + rest).replace("/", "\\"))
    # Cargo may canonicalize paths with the Windows extended-length prefix.
    for value in list(values):
        if re.match(r"^[A-Za-z]:[\\/]", value):
            values.add("\\\\?\\" + value)
    return sorted(values, key=len, reverse=True)


def remap_pairs() -> list[tuple[str, str]]:
    """Most specific path first, so no prefix overlaps an unrelated target."""
    pairs: list[tuple[str, str]] = []

    def add(path: Path | None, replacement: str) -> None:
        if path is None:
            return
        try:
            resolved = path.resolve()
        except OSError:
            resolved = path
        seen: set[Path] = set()
        for candidate in (path, resolved):
            if candidate in seen:
                continue
            seen.add(candidate)
            for variant in _path_variants(candidate):
                if not variant:
                    continue
                pairs.append((variant, replacement))

    cargo_home = Path(os.environ.get("CARGO_HOME", Path.home() / ".cargo"))
    rustup_home = Path(os.environ.get("RUSTUP_HOME", Path.home() / ".rustup"))
    add(ROOT, "/build/ion")
    add(cargo_home, "/cargo")
    add(rustup_home, "/rustup")
    add(Path.home(), "/userhome")
    return pairs


def rustflags_with_remaps() -> list[str]:
    env = os.environ
    if env.get("CARGO_ENCODED_RUSTFLAGS"):
        flags = env["CARGO_ENCODED_RUSTFLAGS"].split("\x1f")
    else:
        flags = shlex.split(env.get("RUSTFLAGS", ""), posix=os.name != "nt")

    for prefix, replacement in remap_pairs():
        rule = f"--remap-path-prefix={prefix}={replacement}"
        if rule not in flags:
            flags.append(rule)
    return flags


def clean_env() -> dict[str, str]:
    env = os.environ.copy()
    # Cargo prefers CARGO_ENCODED_RUSTFLAGS over RUSTFLAGS.  Remove the latter
    # so an ambient value cannot silently replace the remapped flag list.
    env.pop("RUSTFLAGS", None)
    env["CARGO_ENCODED_RUSTFLAGS"] = "\x1f".join(rustflags_with_remaps())
    return env


def run(cmd: list[str], env: dict[str, str]) -> None:
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=ROOT, env=env, check=True)


def sanitize_wheel_sboms(wheel: Path) -> None:
    """Replace cargo-cyclonedx's absolute path+file bom-refs with package URLs.

    cargo-cyclonedx writes the workspace manifest location into bom-ref.  It
    is generated after rustc, so rustc's path remapping does not touch it.
    Rewrite those references in place and refresh RECORD hashes/sizes.
    """
    path_ref = re.compile(rb"path\+file://[^\"#\s]+#")
    with zipfile.ZipFile(wheel) as source:
        members = [(info, source.read(info)) for info in source.infolist()]

    changed = False
    updated: list[tuple[zipfile.ZipInfo, bytes]] = []
    for info, data in members:
        if info.filename.endswith(".json") and "/sboms/" in info.filename and not info.is_dir():
            cleaned = path_ref.sub(b"pkg:cargo/", data)
            if cleaned != data:
                data = cleaned
                changed = True
        updated.append((info, data))
    if not changed:
        return

    # Rebuild RECORD so installed-wheel hash checks remain valid.
    record_name = next((info.filename for info, _ in updated if info.filename.endswith(".dist-info/RECORD")), None)
    if record_name is None:
        raise RuntimeError(f"{wheel.name}: no RECORD member to update")
    record_lines: list[str] = []
    new_members: list[tuple[zipfile.ZipInfo, bytes]] = []
    for info, data in updated:
        if info.filename == record_name:
            continue
        digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode("ascii")
        record_lines.append(f"{info.filename},sha256={digest},{len(data)}")
        new_members.append((info, data))
    record_bytes = ("\n".join(record_lines + [f"{record_name},,"]) + "\n").encode("utf-8")
    for info, _ in updated:
        if info.filename == record_name:
            new_members.append((info, record_bytes))
            break

    tmp = wheel.with_name(wheel.name + ".tmp")
    try:
        with zipfile.ZipFile(tmp, "w") as target:
            for info, data in new_members:
                clone = zipfile.ZipInfo(info.filename, date_time=info.date_time)
                clone.compress_type = info.compress_type
                clone.comment = info.comment
                clone.extra = info.extra
                clone.internal_attr = info.internal_attr
                clone.external_attr = info.external_attr
                clone.create_system = info.create_system
                target.writestr(clone, data)
        os.replace(tmp, wheel)
    finally:
        if tmp.exists():
            tmp.unlink()
    print(f"sanitized SBOM paths in {wheel}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="dist", help="output directory (relative to repository root)")
    parser.add_argument("--wheel-only", action="store_true", help="build only the wheel")
    parser.add_argument("--sdist-only", action="store_true", help="build only the source distribution")
    args = parser.parse_args(argv)
    if args.wheel_only and args.sdist_only:
        parser.error("choose at most one of --wheel-only and --sdist-only")

    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    env = clean_env()
    maturin = shutil.which("maturin")
    if not maturin:
        print("error: maturin is not on PATH; install maturin>=1.9,<2.0", file=sys.stderr)
        return 2

    if not args.sdist_only:
        jobs = str(min(4, os.cpu_count() or 1))
        before = {p.name: p.stat().st_mtime_ns for p in out.glob("*.whl")}
        run([maturin, "build", "--release", "--jobs", jobs, "--out", str(out)], env)
        built = [p for p in out.glob("*.whl") if before.get(p.name) != p.stat().st_mtime_ns]
        if not built:
            print("error: maturin did not produce a wheel", file=sys.stderr)
            return 1
        for wheel in built:
            sanitize_wheel_sboms(wheel)
    if not args.wheel_only:
        run([maturin, "sdist", "--out", str(out)], env)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
