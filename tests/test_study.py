# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""The leakage study: recorded hashes, result file, gates, and every table and number in the report.

Standard library and the files in study/; nothing is sampled here (study/rerun.py does that).
"""

from __future__ import annotations

import os
import pathlib
import sys

ROOT = pathlib.Path(os.environ.get("ION_REPO_ROOT") or pathlib.Path(__file__).resolve().parent.parent).resolve()
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / "study"), str(ROOT / "scripts")]

import check  # noqa: E402
import leakage_report  # noqa: E402


def test_recorded_hashes():
    hashes = check.hashes()
    assert len(hashes) == 12
    assert [name for name, want, got in hashes if want != got] == []


def test_judge_gives_the_result_file_again():
    now, recorded = check.judge()
    assert now == recorded


def test_gates_pass_from_the_counts():
    gates = check.gates()
    assert len(gates) == 14 and max(abs(g["z"]) for g in gates) < 3.5


def test_report_matches_the_raw_counts():
    assert leakage_report.OUT.read_text(encoding="utf-8") == leakage_report.render()


def test_report_numbers_agree_with_the_result_file():
    """A second route to the same numbers: the judge's own output."""
    cells = leakage_report.load()
    recorded = (ROOT / "study" / "MAIN-RESULT-2026-12-28.txt").read_text(encoding="utf-8")
    for (d, basis, arm), (errors, shots) in cells.items():
        assert "\n%d %s %s %d %d " % (d, basis, arm, errors, shots) in recorded
    for arm in leakage_report.ARMS[1:]:
        for d in leakage_report.DISTANCES:
            x = leakage_report.ratio(cells[d, "z", "full"], cells[d, "z", arm])
            if x:
                assert "d%d: %.3g (%.3g to %.3g);" % (d, *x) in recorded


def test_control_one_changed_count_is_caught():
    cells = leakage_report.load()
    errors, shots = cells[5, "x", "full"]
    cells[5, "x", "full"] = (errors + 1, shots)
    assert leakage_report.render(cells) != leakage_report.OUT.read_text(encoding="utf-8")


def test_figures_are_there():
    for name in ("logical-error", "ratios"):
        for suffix in (".png", ".svg"):
            assert (ROOT / "docs" / "figures" / (name + suffix)).stat().st_size > 10_000
