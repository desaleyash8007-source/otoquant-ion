# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""The speed figures: rules and circuits as hashed, ratios, verdicts and printed tables from the raw timings. Times nothing."""

from __future__ import annotations

import importlib.util
import os
import pathlib
import sys

ROOT = pathlib.Path(os.environ.get("ION_REPO_ROOT") or pathlib.Path(__file__).resolve().parent.parent).resolve()
sys.dont_write_bytecode = True
_spec = importlib.util.spec_from_file_location("ion_bench_check", ROOT / "bench" / "check.py")
bench = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bench)


def test_rules_and_circuits_are_the_hashed_files():
    assert bench.hashes() == ([], 20)


def test_ratios_verdicts_and_tables_follow_from_the_raw_timings():
    bad, rows, seen = bench.problems(*bench.load())
    assert bad == []
    assert len(rows) == 85 + 18 and seen == 8 + 13
    assert all(r[5].startswith("FASTER") for r in rows)


def test_control_a_changed_timing_is_caught():
    race, extra = bench.load()
    race[0]["ours"] = [x * 1.01 for x in race[0]["ours"]]
    assert bench.problems(race, extra)[0]


def test_control_a_changed_table_is_caught():
    race, extra = bench.load()
    row = min((r for r in race if r["rival"] == "qliff" and r["noise"] == "pauli"), key=lambda r: r["ratio"])
    row["ours"] = [x * 1.05 for x in row["ours"]]
    row["ratio"] *= 1.05
    assert any("README.md" in b for b in bench.problems(race, extra)[0])
