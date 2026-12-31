# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Every fenced code block in README.md and docs/ is extracted and run as written.

Python blocks run with the current (installed-wheel) interpreter from a clean
temporary directory.  Shell blocks run inside a fresh virtual environment whose
bin/Scripts directory is first on PATH, so `pip`, `pytest` and friends target
that environment rather than the developer's.  A nested pytest run (the README
checks block) skips this file through ION_DOC_BLOCK to avoid recursion.
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
import venv
from pathlib import Path

import pytest


def _find_root() -> Path:
    env_root = os.environ.get("ION_REPO_ROOT")
    if env_root:
        return Path(env_root).resolve()
    return Path(__file__).resolve().parent.parent


ROOT = _find_root()
FENCE = re.compile(r"^```([^\n`]*)\n(.*?)^```\s*$", re.MULTILINE | re.DOTALL)


def _blocks() -> list[tuple[str, int, str, str]]:
    if not (ROOT / "README.md").is_file():
        raise FileNotFoundError(f"README.md not found under {ROOT} (set ION_REPO_ROOT if running outside the repo)")
    found: list[tuple[str, int, str, str]] = []
    paths = [ROOT / "README.md", *sorted((ROOT / "docs").rglob("*.md"))]
    for path in paths:
        text = path.read_text(encoding="utf-8")
        for index, match in enumerate(FENCE.finditer(text), 1):
            lang = match.group(1).strip().lower()
            code = match.group(2)
            found.append((path.relative_to(ROOT).as_posix(), index, lang, code))
    return found


BLOCKS = _blocks()


def _clean_env(venv_dir: Path | None = None) -> dict[str, str]:
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    env["CARGO_BUILD_JOBS"] = "4"
    env["RUST_TEST_THREADS"] = "4"
    if venv_dir is not None:
        bindir = venv_dir / ("Scripts" if os.name == "nt" else "bin")
        env["PATH"] = str(bindir) + os.pathsep + env.get("PATH", "")
        env["VIRTUAL_ENV"] = str(venv_dir)
    return env


def _run_python(code: str, cwd: Path) -> None:
    result = subprocess.run(
        [sys.executable, "-"],
        input=code,
        text=True,
        cwd=cwd,
        env=_clean_env(),
        capture_output=True,
        timeout=600,
    )
    assert result.returncode == 0, (
        f"python block exited {result.returncode}\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
    )


def _run_shell_block(code: str, cwd: Path, env: dict[str, str], scratch: Path) -> None:
    if os.name == "nt":
        comspec = os.environ.get("COMSPEC", "cmd.exe")
        for number, line in enumerate(code.splitlines(), 1):
            if not line.strip():
                continue
            script = scratch / f"line-{number}.bat"
            script.write_text("@echo off\r\n" + line + "\r\n", encoding="utf-8")
            result = subprocess.run(
                [comspec, "/d", "/c", str(script)],
                cwd=cwd,
                env=env,
                capture_output=True,
                text=True,
                timeout=2400,
            )
            assert result.returncode == 0, (
                f"shell line {number} exited {result.returncode}: {line!r}\n"
                f"STDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
            )
    else:
        result = subprocess.run(
            ["/bin/sh", "-e", "-c", code],
            cwd=cwd,
            env=env,
            capture_output=True,
            text=True,
            timeout=2400,
        )
        assert result.returncode == 0, (
            f"shell block exited {result.returncode}\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
        )


@pytest.mark.skipif(os.environ.get("ION_DOC_BLOCK") == "1", reason="inside README checks block")
@pytest.mark.parametrize(
    ("doc", "index", "lang", "code"),
    BLOCKS,
    ids=[f"{doc}#{index}-{lang or 'shell'}" for doc, index, lang, _ in BLOCKS],
)
def test_doc_code_block(doc: str, index: int, lang: str, code: str) -> None:
    assert code.strip(), f"{doc} block {index} is empty"
    scratch_root = ROOT / "release"
    scratch_root.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="ion-docs-", dir=scratch_root) as tmp:
        scratch = Path(tmp)
        if lang in ("python", "py"):
            run_dir = scratch / "run"
            run_dir.mkdir()
            _run_python(code, run_dir)
        elif lang in ("", "sh", "bash", "shell", "console"):
            venv_dir = scratch / "venv"
            venv.EnvBuilder(with_pip=True).create(venv_dir)
            env = _clean_env(venv_dir)
            env["ION_DOC_BLOCK"] = "1"
            _run_shell_block(code, ROOT, env, scratch)
        else:
            pytest.fail(f"{doc} block {index}: unsupported code fence language {lang!r}")
