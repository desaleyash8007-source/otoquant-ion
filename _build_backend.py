# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""PEP 517 bridge to maturin that remaps host paths on every build.

Maturin's stock backend builds a wheel whose Rust panic locations and SBOM
bom-refs contain the builder's home directory.  This tiny backend delegates
the build to `maturin pep517` with CARGO_ENCODED_RUSTFLAGS carrying path
remappings, then sanitizes cargo-cyclonedx path references and RECORD.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "scripts"))
from build_package import clean_env, sanitize_wheel_sboms  # noqa: E402


def _maturin() -> str:
    exe = shutil.which("maturin")
    if not exe:
        raise RuntimeError("maturin>=1.9,<2.0 must be installed in the build environment")
    return exe


def _run(args: list[str]) -> None:
    env = clean_env()
    env.setdefault("CARGO_BUILD_JOBS", str(min(4, os.cpu_count() or 1)))
    subprocess.run([_maturin(), "pep517", *args], cwd=ROOT, env=env, check=True)


def get_requires_for_build_wheel(config_settings=None) -> list[str]:
    return []


def get_requires_for_build_sdist(config_settings=None) -> list[str]:
    return []


def prepare_metadata_for_build_wheel(metadata_directory: str, config_settings=None) -> str:
    out = Path(metadata_directory).resolve()
    out.mkdir(parents=True, exist_ok=True)
    _run(["write-dist-info", "--metadata-directory", str(out)])
    dist_infos = sorted(out.glob("*.dist-info"), key=lambda p: p.stat().st_mtime_ns)
    if not dist_infos:
        raise RuntimeError(f"maturin did not create a .dist-info directory in {out}")
    return dist_infos[-1].name


def build_wheel(wheel_directory: str, config_settings=None, metadata_directory=None) -> str:
    out = Path(wheel_directory).resolve()
    out.mkdir(parents=True, exist_ok=True)
    before = {p.name: p.stat().st_mtime_ns for p in out.glob("*.whl")}
    jobs = str(min(4, os.cpu_count() or 1))
    _run(["build-wheel", "--jobs", jobs, "--out", str(out)])
    built = sorted(
        (p for p in out.glob("*.whl") if before.get(p.name) != p.stat().st_mtime_ns),
        key=lambda p: p.stat().st_mtime_ns,
    )
    if not built:
        raise RuntimeError(f"maturin did not produce a wheel in {out}")
    for wheel in built:
        sanitize_wheel_sboms(wheel)
    return built[-1].name


def build_sdist(sdist_directory: str, config_settings=None) -> str:
    out = Path(sdist_directory).resolve()
    out.mkdir(parents=True, exist_ok=True)
    before = {p.name: p.stat().st_mtime_ns for p in out.glob("*.tar.gz")}
    _run(["write-sdist", "--sdist-directory", str(out)])
    built = sorted(
        (p for p in out.glob("*.tar.gz") if before.get(p.name) != p.stat().st_mtime_ns),
        key=lambda p: p.stat().st_mtime_ns,
    )
    if not built:
        raise RuntimeError(f"maturin did not produce an sdist in {out}")
    return built[-1].name
