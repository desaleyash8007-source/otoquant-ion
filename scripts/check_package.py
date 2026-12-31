#!/usr/bin/env python3
# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Search every file in wheels and sdists for personal paths or user names.

Exit status is 0 only when no name or content in an archive contains the path of
this source tree, a user's home path, or a path component equal to the current
account name. The author's name in LICENSE and the metadata is not a path and is
not flagged.
"""

from __future__ import annotations

import argparse
import getpass
import re
import sys
import tarfile
import zipfile
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent

# Paths that reveal a person's machine: Windows user profiles, Unix home
# directories, and the directory this copy of the source is in.
HOME_PATH_PATTERNS = [
    re.compile(rb"[A-Za-z]:[\\/]+Users[\\/]+[^\\/\x00\r\n\"'<>|]+", re.IGNORECASE),
    re.compile(rb"(?:^|[\s\x00\"'=(])/(?:home|Users)/[^/\x00\r\n\"'<> ]+"),
    re.compile(rb"(?:^|[\s\x00\"'=(])/root/[^/\x00\r\n\"'<> ]+"),
    re.compile(re.escape(str(ROOT).encode()), re.IGNORECASE),
    re.compile(re.escape(ROOT.as_posix().encode()), re.IGNORECASE),
]
# Also catch the active account as a path component, including when it is not
# under a standard home directory.  This deliberately does not match prose.
LOCAL_USER = getpass.getuser()
if LOCAL_USER and len(LOCAL_USER) >= 3:
    escaped = re.escape(LOCAL_USER.encode("utf-8", "replace"))
    HOME_PATH_PATTERNS.append(re.compile(rb"[\\/]" + escaped + rb"[\\/]", re.IGNORECASE))


def archive_members(path: Path) -> list[tuple[str, bytes]]:
    lower = path.name.lower()
    if lower.endswith((".whl", ".zip")):
        with zipfile.ZipFile(path) as archive:
            return [(info.filename, archive.read(info)) for info in archive.infolist() if not info.is_dir()]
    if lower.endswith((".tar.gz", ".tgz", ".tar")):
        with tarfile.open(path, "r:*") as archive:
            members: list[tuple[str, bytes]] = []
            for info in archive.getmembers():
                if not info.isfile():
                    continue
                stream = archive.extractfile(info)
                members.append((info.name, stream.read() if stream else b""))
            return members
    raise ValueError(f"unsupported archive type: {path}")


def scan_bytes(data: bytes, *, member: str, archive: str) -> list[str]:
    findings: list[str] = []
    for pattern in HOME_PATH_PATTERNS:
        for match in pattern.finditer(data):
            start = max(0, match.start() - 32)
            end = min(len(data), match.end() + 64)
            context = data[start:end]
            printable = "".join(chr(c) if 32 <= c < 127 else "." for c in context)
            findings.append(
                f"{archive}:{member}: match {match.group(0)!r} at byte {match.start()} context={printable!r}"
            )
            # One report per pattern per member is enough to diagnose the leak.
            break
    return findings


def scan_archive(path: Path) -> tuple[int, list[str]]:
    findings: list[str] = []
    members = archive_members(path)
    for name, data in members:
        name_bytes = name.encode("utf-8", "replace")
        findings.extend(scan_bytes(name_bytes, member=name, archive=path.name))
        findings.extend(scan_bytes(data, member=f"{name} ({len(data)} bytes)", archive=path.name))
    return len(members), findings


def discover(extra_args: list[str]) -> list[Path]:
    if extra_args:
        archives: list[Path] = []
        for raw in extra_args:
            candidate = Path(raw)
            if candidate.is_dir():
                archives.extend(
                    p
                    for p in sorted(candidate.iterdir())
                    if p.name.lower().endswith((".whl", ".tar.gz", ".tgz", ".zip", ".tar"))
                )
            else:
                archives.append(candidate)
        return archives
    dist = ROOT / "dist"
    return (
        [p for p in sorted(dist.iterdir()) if p.name.lower().endswith((".whl", ".tar.gz", ".tgz"))]
        if dist.is_dir()
        else []
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", nargs="*", help="archives or directories (default: dist/)")
    args = parser.parse_args(argv)
    archives = discover(args.archives)
    if not archives:
        print("error: no wheel or sdist archives found", file=sys.stderr)
        return 2

    all_findings: list[str] = []
    total_members = 0
    for archive in archives:
        if not archive.is_file():
            print(f"error: archive not found: {archive}", file=sys.stderr)
            return 2
        count, findings = scan_archive(archive)
        total_members += count
        print(f"{archive}: {count} files searched, {len(findings)} hit(s)")
        all_findings.extend(findings)

    if all_findings:
        print(f"\nFAIL: {len(all_findings)} personal path/user-name hit(s):", file=sys.stderr)
        for finding in all_findings:
            print(f"  {finding}", file=sys.stderr)
        return 1
    print(f"OK: searched {len(archives)} archive(s), {total_members} files, no personal paths or user names")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
