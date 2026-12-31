#!/usr/bin/env python3
# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Rebuild OtoQuant Ion from zero and check it end to end.

Creates a fresh working directory under release/ (or --work-dir), rebuilds
the wheel and sdist with zero reuse of prior target/ or dist/ artifacts, stops
if the build fails, then runs the other checks at the same time. Prints one line
per check and exits non-zero if any of them failed.
"""

from __future__ import annotations

import argparse
import base64
import io
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
import venv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent
FENCE = re.compile(r"^```([^\n`]*)\n(.*?)^```\s*$", re.MULTILINE | re.DOTALL)
SKIP_TREE = {"target", "dist", "release", "logs", ".git", ".venv", "__pycache__", ".pytest_cache"}
WHEEL_TEST_FILES = [
    "test_emission.py",
    "test_routes.py",
    "test_leakage.py",
    "test_input.py",
    "test_bad_input.py",
    "test_study.py",
    "test_bench.py",
]


def _readme_python_block() -> str:
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    for match in FENCE.finditer(text):
        lang = match.group(1).strip().lower()
        if lang in ("python", "py"):
            return match.group(2)
    raise RuntimeError("no Python code block found in README.md")


def _base_env(target_dir: Path) -> dict[str, str]:
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    env["CARGO_TARGET_DIR"] = str(target_dir)
    env["CARGO_BUILD_JOBS"] = "4"
    env["RUST_TEST_THREADS"] = "4"
    return env


def _run_logged(
    cmd: list[str],
    *,
    cwd: Path,
    env: dict[str, str],
    log_path: Path,
    input_data: bytes | str | None = None,
    timeout: int = 3600,
) -> subprocess.CompletedProcess[bytes]:
    stdin_bytes = input_data.encode("utf-8") if isinstance(input_data, str) else input_data
    proc = subprocess.run(
        cmd,
        cwd=cwd,
        env=env,
        input=stdin_bytes,
        capture_output=True,
        timeout=timeout,
    )
    parts: list[str] = [f"+ {' '.join(cmd)}\n(cwd={cwd})\n(exit={proc.returncode})\n"]
    if proc.stdout:
        parts.append("--- STDOUT ---\n" + proc.stdout.decode("utf-8", errors="replace"))
    if proc.stderr:
        parts.append("--- STDERR ---\n" + proc.stderr.decode("utf-8", errors="replace"))
    log_path.write_text("\n".join(parts), encoding="utf-8")
    return proc


def _venv_python(venv_dir: Path) -> Path:
    return venv_dir / ("Scripts/python.exe" if os.name == "nt" else "bin/python")


def _source_tar_bytes() -> bytes:
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w") as tf:
        for path in sorted(ROOT.rglob("*")):
            rel = path.relative_to(ROOT)
            if any(part in SKIP_TREE for part in rel.parts):
                continue
            if path.is_file():
                info = tf.gettarinfo(str(path), arcname=rel.as_posix())
                if rel.as_posix().startswith("scripts/") or rel.suffix == ".sh":
                    info.mode = 0o755
                with path.open("rb") as fh:
                    tf.addfile(info, fh)
    return buf.getvalue()


def _parse_pytest_summary(text: str) -> tuple[int, int]:
    passed = sum(int(m.group(1)) for m in re.finditer(r"(\d+)\s+passed", text))
    skipped = sum(int(m.group(1)) for m in re.finditer(r"(\d+)\s+skipped", text))
    return passed, skipped


def _run_readme_check_script(expected_venv: Path) -> str:
    code = _readme_python_block()
    return (
        "import pathlib, sys\n"
        "import otoquant_ion as oi\n"
        f"root = pathlib.Path({str(ROOT)!r}).resolve()\n"
        f"venv = pathlib.Path({str(expected_venv)!r}).resolve()\n"
        "mod_path = pathlib.Path(oi.__file__).resolve()\n"
        "assert venv in mod_path.parents, f'imported wrong copy: {mod_path}'\n"
        "assert all(pathlib.Path(p or '.').resolve() != root for p in sys.path), f'source root on sys.path: {sys.path}'\n"
        "print(f'IMPORTED {mod_path}')\n"
        "print(f'VERSION {oi.__version__}')\n" + code
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--work-dir", help="fresh directory to build and verify into (default: release/verify-<ts>-<pid>)"
    )
    parser.add_argument(
        "--wsl",
        metavar="DISTRIBUTION",
        help="on Windows, also build and run in this WSL distribution (needs python3 with venv, maturin and Rust)",
    )
    args = parser.parse_args(argv)

    tag = f"{time.strftime('%Y%m%d-%H%M%S')}-{os.getpid()}"
    if args.work_dir:
        work_dir = Path(args.work_dir).resolve()
        if work_dir.exists() and any(work_dir.iterdir()):
            print(f"[FAIL] setup: --work-dir {work_dir} already exists and is not empty", flush=True)
            return 2
        work_dir.mkdir(parents=True, exist_ok=True)
    else:
        work_dir = ROOT / "release" / f"verify-{tag}"
        work_dir.mkdir(parents=True, exist_ok=False)

    logs_dir = work_dir / "logs"
    dist_dir = work_dir / "dist"
    target_dir = work_dir / "target"
    venv_dir = work_dir / "venv"
    run_dir = work_dir / "run"
    isolated_dir = work_dir / "isolated"
    for d in (logs_dir, dist_dir, target_dir, run_dir, isolated_dir / "tests"):
        d.mkdir(parents=True, exist_ok=True)

    env = _base_env(target_dir)

    def fail(step: str, msg: str, log_path: Path | None = None) -> int:
        extra = f" (log: {log_path})" if log_path else ""
        print(f"[FAIL] {step}: {msg}{extra}", flush=True)
        return 1

    # 1. build wheel and sdist from zero
    log = logs_dir / "01-build.log"
    res = _run_logged(
        [sys.executable, str(ROOT / "scripts" / "build_package.py"), "--out", str(dist_dir)],
        cwd=ROOT,
        env=env,
        log_path=log,
    )
    if res.returncode != 0:
        return fail("build", f"build_package.py exited {res.returncode}", log)
    wheels = sorted(dist_dir.glob("*.whl"))
    sdists = sorted(dist_dir.glob("*.tar.gz"))
    if len(wheels) != 1 or len(sdists) != 1:
        return fail("build", f"expected 1 wheel and 1 sdist, got {len(wheels)} and {len(sdists)}", log)
    wheel = wheels[0]
    print(f"[PASS] build: built {wheel.name} and {sdists[0].name}", flush=True)

    # 2. scan every file in wheel and sdist for personal paths or user names
    log = logs_dir / "02-check-package.log"
    res = _run_logged(
        [sys.executable, str(ROOT / "scripts" / "check_package.py"), str(dist_dir)],
        cwd=ROOT,
        env=env,
        log_path=log,
    )
    if res.returncode != 0:
        return fail("scan", f"check_package.py exited {res.returncode}", log)
    scan_line = res.stdout.decode("utf-8", errors="replace").strip().splitlines()[-1]
    print(f"[PASS] scan: {scan_line}", flush=True)

    # 3. fresh venv, install wheel, import & run README example
    log = logs_dir / "03-readme.log"
    venv.EnvBuilder(with_pip=True).create(venv_dir)
    python = _venv_python(venv_dir)
    res = _run_logged(
        [str(python), "-m", "pip", "install", str(wheel)],
        cwd=run_dir,
        env=env,
        log_path=log,
    )
    if res.returncode != 0:
        return fail("readme-example", f"pip install failed with exit {res.returncode}", log)
    log_run = logs_dir / "03b-readme-run.log"
    res = _run_logged(
        [str(python), "-"],
        cwd=run_dir,
        env=env,
        input_data=_run_readme_check_script(venv_dir),
        log_path=log_run,
    )
    if res.returncode != 0:
        return fail("readme-example", f"README Python example exited {res.returncode}", log_run)
    imported_line = next(
        (ln for ln in res.stdout.decode("utf-8", errors="replace").splitlines() if ln.startswith("IMPORTED ")),
        "IMPORTED ?",
    )
    print(f"[PASS] readme-example: {imported_line}", flush=True)

    # 5. isolated test suite against the installed wheel
    log_deps = logs_dir / "05a-install-test-deps.log"
    res = _run_logged(
        [str(python), "-m", "pip", "install", "pytest", "scipy", "pytest-xdist", "stim==1.16.0", "pymatching==2.4.0"],
        cwd=isolated_dir,
        env=env,
        log_path=log_deps,
    )
    if res.returncode != 0:
        return fail("tests-deps", f"installing test deps failed with exit {res.returncode}", log_deps)

    for test_file in (ROOT / "tests").glob("*.py"):
        shutil.copy2(test_file, isolated_dir / "tests" / test_file.name)
    # Stop pytest from walking up into ROOT/pyproject.toml so ROOT is never added to sys.path.
    (isolated_dir / "pytest.ini").write_text("[pytest]\ntestpaths = tests\n", encoding="utf-8")

    # Verify imported copy from isolated_dir before running tests
    log_imp = logs_dir / "05b-isolated-import.log"
    imp_probe = (
        "import pathlib, sys\n"
        "import otoquant_ion as oi\n"
        f"root = pathlib.Path({str(ROOT)!r}).resolve()\n"
        f"venv = pathlib.Path({str(venv_dir)!r}).resolve()\n"
        "mod = pathlib.Path(oi.__file__).resolve()\n"
        "assert venv in mod.parents, f'imported {mod}, expected inside {venv}'\n"
        "assert all(pathlib.Path(p or '.').resolve() != root for p in sys.path), f'source root on sys.path: {sys.path}'\n"
        "print(f'ISOLATED_IMPORTED {mod}')\n"
    )
    res = _run_logged([str(python), "-"], cwd=isolated_dir, env=env, input_data=imp_probe, log_path=log_imp)
    if res.returncode != 0:
        return fail("tests-import", f"isolated import check failed with exit {res.returncode}", log_imp)

    iso_env = dict(env)
    iso_env["RAYON_NUM_THREADS"] = "1"
    iso_env["ION_REPO_ROOT"] = str(ROOT)  # test_study.py reads study/ and docs/
    isolated_import = res.stdout.decode("utf-8", errors="replace").strip().splitlines()[-1]

    # 4. on request: the same in a temporary folder of a WSL distribution
    def linux() -> int:
        if not args.wsl:
            print("[SKIP] linux: --wsl not given", flush=True)
            return 0
        log = logs_dir / "04-wsl.log"
        tar_bytes = _source_tar_bytes()
        readme_py = _readme_python_block()
        wsl_script = "\n".join(
            [
                "set -euo pipefail",
                'export PATH="$HOME/.local/bin:$HOME/.cargo/bin:$PATH"',
                'VDIR="$(mktemp -d)"',
                "trap 'rm -rf \"$VDIR\"' EXIT",
                'mkdir -p "$VDIR/src" "$VDIR/dist" "$VDIR/target" "$VDIR/run"',
                'tar -xf - -C "$VDIR/src"',
                'cd "$VDIR/src"',
                'export CARGO_TARGET_DIR="$VDIR/target"',
                "export CARGO_BUILD_JOBS=4",
                'python3 scripts/build_package.py --wheel-only --out "$VDIR/dist"',
                'python3 scripts/check_package.py "$VDIR/dist"',
                'python3 -m venv "$VDIR/venv"',
                '"$VDIR/venv/bin/python" -m pip install "$VDIR/dist/"*.whl',
                'cd "$VDIR/run"',
                "\"$VDIR/venv/bin/python\" - << 'PYEOF'",
                "import pathlib",
                "import otoquant_ion as oi",
                "mod = pathlib.Path(oi.__file__).resolve()",
                "assert 'site-packages' in mod.parts, f'wrong import: {mod}'",
                "print(f'WSL_IMPORTED {mod}')",
                readme_py.rstrip(),
                "PYEOF",
            ]
        )
        wsl_b64 = base64.b64encode(wsl_script.encode("utf-8")).decode("ascii")
        wsl_sh = f"/tmp/ion-verify-{tag}.sh"
        wsl_cmd = f"echo {wsl_b64} | base64 -d > {wsl_sh} && trap 'rm -f {wsl_sh}' EXIT && bash {wsl_sh}"
        res = _run_logged(
            ["wsl", "-d", args.wsl, "--", "bash", "-lc", wsl_cmd],
            cwd=work_dir,
            env=env,
            input_data=tar_bytes,
            log_path=log,
        )
        if res.returncode != 0:
            return fail("linux", f"build or run in WSL {args.wsl} exited {res.returncode}", log)
        wsl_imp = next(
            (ln for ln in res.stdout.decode("utf-8", errors="replace").splitlines() if ln.startswith("WSL_IMPORTED ")),
            "WSL_IMPORTED ?",
        )
        print(f"[PASS] linux: {wsl_imp}", flush=True)
        return 0

    def wheel_tests() -> int:
        log = logs_dir / "05c-tests.log"
        res = _run_logged(
            [str(python), "-m", "pytest", "-n", "5", "--dist", "worksteal", *(f"tests/{f}" for f in WHEEL_TEST_FILES)],
            cwd=isolated_dir,
            env=iso_env,
            log_path=log,
        )
        if res.returncode != 0:
            return fail("tests", f"pytest exited {res.returncode}", log)
        passed, skipped = _parse_pytest_summary(res.stdout.decode("utf-8", errors="replace"))
        print(f"[PASS] tests: {passed} passed, {skipped} skipped ({isolated_import})", flush=True)
        return 0

    # 6. executable docs code blocks
    def docs() -> int:
        log_docs = logs_dir / "06-test-docs.log"
        docs_env = dict(env)
        docs_env["ION_REPO_ROOT"] = str(ROOT)
        docs_env["RAYON_NUM_THREADS"] = "1"
        docs_env["PYTEST_ADDOPTS"] = "-n 4"  # also for the pytest run inside the README block
        res = _run_logged(
            [str(python), "-m", "pytest", "tests/test_docs.py", "-q"],
            cwd=isolated_dir,
            env=docs_env,
            log_path=log_docs,
            timeout=7200,  # builds the package and runs every test again; slow on a busy laptop
        )
        if res.returncode != 0:
            return fail("docs", f"test_docs.py exited {res.returncode}", log_docs)
        docs_p, docs_sk = _parse_pytest_summary(res.stdout.decode("utf-8", errors="replace"))
        print(f"[PASS] docs: {docs_p} passed, {docs_sk} skipped in tests/test_docs.py", flush=True)
        return 0

    # 7. third-party licence file, report and result files against the raw counts
    def files() -> int:
        for name, script in (("licences", "third_party_licenses.py"), ("report", "leakage_report.py")):
            log = logs_dir / f"07-{name}.log"
            res = _run_logged(
                [sys.executable, str(ROOT / "scripts" / script), "--check"], cwd=ROOT, env=env, log_path=log
            )
            if res.returncode != 0:
                return fail(name, f"{script} --check exited {res.returncode}", log)
            print(f"[PASS] {name}: {res.stdout.decode('utf-8', errors='replace').strip().splitlines()[-1]}", flush=True)
        return 0

    # 8. sample the distance-3 cells of the leakage study again with the installed wheel
    def study() -> int:
        log = logs_dir / "08-study-rerun.log"
        res = _run_logged(
            [str(python), "-B", str(ROOT / "study" / "rerun.py")],
            cwd=isolated_dir,
            env={**env, "RAYON_NUM_THREADS": "2"},
            log_path=log,
            timeout=1800,
        )
        if res.returncode != 0:
            return fail("study-rerun", f"rerun.py exited {res.returncode}", log)
        print(
            f"[PASS] study-rerun: {res.stdout.decode('utf-8', errors='replace').strip().splitlines()[-1]}", flush=True
        )
        return 0

    with ThreadPoolExecutor() as pool:
        jobs = [pool.submit(check) for check in (linux, wheel_tests, docs, files, study)]
        if any([job.result() for job in jobs]):
            return 1

    print(f"[PASS] verify_release: all checks succeeded in {work_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
