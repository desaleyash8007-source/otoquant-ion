#!/usr/bin/env bash
# ci_wheel.sh PYTHON: build one wheel for that Python, scan it, install it into a fresh environment and test it.
set -euo pipefail
python="$1"
root="$(pwd)"

"$python" -m venv .ci-venv
if [ -x .ci-venv/Scripts/python.exe ]; then bin="$root/.ci-venv/Scripts"; else bin="$root/.ci-venv/bin"; fi
export VIRTUAL_ENV="$root/.ci-venv" PATH="$bin:$PATH"

python -m pip install "maturin==${MATURIN_VERSION:-1.14.1}"
python scripts/build_package.py --wheel-only --out dist
python scripts/check_package.py dist
python -m pip install dist/*.whl pytest scipy "stim>=1.15"

# the tests run from a copy, so that only the installed wheel can be imported
work="$(mktemp -d)"
cp -r tests "$work/tests"
rm "$work/tests/test_docs.py"   # builds from source again; scripts/verify_release.py runs it
cd "$work"
ION_REPO_ROOT="$root" RAYON_NUM_THREADS=2 python -m pytest tests -q -p no:cacheprovider
