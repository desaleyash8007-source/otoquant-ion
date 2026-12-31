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
    assert bench.hashes() == ([], 23)


def test_ratios_verdicts_and_tables_follow_from_the_raw_timings():
    bad, rows, seen = bench.problems(*bench.load())
    assert bad == []
    assert len(rows) == 85 + 18 and seen == 8 + 11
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


def test_newer_race_and_its_table_follow_from_the_raw_timings():
    bad, done, skipped, lines = bench.newer(bench.load_newer())
    assert bad == []
    assert (len(done), len(skipped), lines) == (148, 2, 18)
    assert all(word.startswith("FASTER") for _, word in done)


def test_control_a_changed_newer_timing_and_table_are_caught():
    race = bench.load_newer()
    row = min((r for r in race if "ratio" in r), key=lambda r: r["ratio"])
    row["ours"] = [x * 1.05 for x in row["ours"]]
    assert any(b.startswith("Linux ellis") for b in bench.newer(race)[0])
    row["ratio"] *= 1.05
    assert any(b.startswith("README.md") for b in bench.newer(race)[0])
