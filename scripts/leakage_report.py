#!/usr/bin/env python3
# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Write docs/LEAKAGE-STUDY.md from study/report_template.md and the raw counts in study/.

    python scripts/leakage_report.py          rewrite the report
    python scripts/leakage_report.py --check  fail if the report does not match the data

Standard library only. Every number in the report comes from here; the sentences that state a direction
("above 1", "not resolved") are checked against the intervals below, so changed data stops the script.
"""

from __future__ import annotations

import json
import math
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
STUDY = ROOT / "study"
OUT = ROOT / "docs" / "LEAKAGE-STUDY.md"
DISTANCES = (3, 5, 7, 9, 11)
ARMS = ("full", "full_lru", "gate_leak_only", "leak_as_depol", "pauli_only")
MIN_ERRORS = 20
sys.path.insert(0, str(STUDY))
import check  # noqa: E402  (study/check.py, standard library only)


def load(folder: pathlib.Path = STUDY / "results-hp") -> dict:
    """{(d, basis, arm): (errors, shots)} from the raw chunk files."""
    cells = {}
    for f in sorted(folder.glob("*.jsonl")):
        rows = [json.loads(line) for line in f.read_text(encoding="utf-8").splitlines() if line.strip()]
        assert [r["chunk"] for r in rows] == list(range(len(rows))), "broken file " + f.name
        k, n = sum(r["errors"] for r in rows), sum(r["shots"] for r in rows)
        assert k >= 200 or n >= 5e7, "cell stopped early: " + f.name
        cells[rows[0]["d"], rows[0]["basis"], rows[0]["arm"]] = (k, n)
    assert len(cells) == 50
    return cells


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    p = k / n
    d = 1 + z * z / n
    m = (p + z * z / 2 / n) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / d
    return m - h, m + h


def ratio(a, b):
    """(ratio, low, high) with a 95 % log-normal interval, or None if either side has under 20 errors."""
    (k, n), (j, m) = a, b
    if k < MIN_ERRORS or j < MIN_ERRORS:
        return None
    r = k / n / (j / m)
    s = math.exp(1.96 * math.sqrt(1 / k + 1 / j))
    return r, r / s, r * s


def verdict(x) -> str:
    if x is None:
        return "none"
    return "above" if x[1] > 1 else "below" if x[2] < 1 else "open"


def num(x: float) -> str:
    return "%.3g" % x


def point(c, d, basis, arm) -> str:
    k, n = c[d, basis, arm]
    lo, hi = wilson(k, n)
    if k < MIN_ERRORS:
        return "< %s" % num(hi)
    return "%s (%s to %s)" % (num(k / n), num(lo), num(hi))


def table(header: list[str], rows: list[list[str]]) -> str:
    return "\n".join("| " + " | ".join(r) + " |" for r in [header, ["---"] * len(header), *rows])


def rtext(x) -> str:
    return "no ratio" if x is None else "%s (%s to %s)" % (num(x[0]), num(x[1]), num(x[2]))


def ratio_table(c, other: str) -> str:
    return table(
        ["d", "Z basis", "X basis"],
        [[str(d)] + [rtext(ratio(c[d, b, "full"], c[d, b, other])) for b in "zx"] for d in DISTANCES],
    )


def check_claims(c) -> None:
    def seq(other, basis):
        return [verdict(ratio(c[d, basis, "full"], c[d, basis, other])) for d in DISTANCES]

    up, down, unclear, none = "above", "below", "open", "none"
    assert seq("pauli_only", "z") == [up, up, up, up, none]
    assert seq("pauli_only", "x") == [unclear, unclear, up, up, up]
    assert seq("leak_as_depol", "z") == [up, up, up, up, none]
    assert seq("leak_as_depol", "x") == [up, up, up, up, up]
    assert seq("gate_leak_only", "z") == [up, up, up, up, none]
    assert seq("gate_leak_only", "x") == [unclear, unclear, up, up, up]
    assert seq("full_lru", "z") == [down, down, up, up, up]
    assert seq("full_lru", "x") == [down, down, down, unclear, up]

    def suppression(arm, basis, d):
        return ratio(c[d, basis, arm], c[d + 2, basis, arm])

    assert suppression("full", "z", 9)[2] < suppression("full", "z", 5)[1]  # smallest at the largest distance
    assert suppression("full", "x", 9)[2] < suppression("full", "x", 3)[1]
    assert suppression("full_lru", "z", 9)[1] > suppression("full_lru", "z", 3)[2]
    assert all(c[11, "z", a][0] < MIN_ERRORS for a in ("gate_leak_only", "leak_as_depol", "pauli_only"))


def constants() -> dict[str, str]:
    """Noise rates as written in study/common.py."""
    text = (STUDY / "common.py").read_text(encoding="utf-8")

    def grab(pattern):
        return [float(x) for x in re.search(pattern, text).groups()]

    f1, inf1 = grab(r"P1 = ([\d.]+) \* ([\d.e-]+)")
    f2, inf2 = grab(r"P2 = ([\d.]+) \* ([\d.e-]+)")
    (leak1,) = grab(r"E1 = ([\d.e-]+) /")
    (leak2,) = grab(r"E2 = ([\d.e-]+) /")
    pm0, pm1, pmem = grab(r"PM0, PM1, PMEM = ([\d.e-]+), ([\d.e-]+), ([\d.e-]+)")
    p1, p2 = f1 * inf1, f2 * inf2
    return dict(
        inf1=num(inf1),
        inf2=num(inf2),
        p1=num(p1),
        p2=num(p2),
        leak1=num(leak1),
        leak2=num(leak2),
        em1=num(leak1 / (0.5 * p1)),
        em2=num(leak2 / (0.5 * p2)),
        pm0=num(pm0),
        pm1=num(pm1),
        pmem=num(pmem),
        pmem_l=num(0.8 * pmem),
        pmem_z=num(0.2 * pmem),
    )


def doi() -> str | None:
    m = re.search(r"^doi:\s*\"?([^\"\s]+)", (ROOT / "CITATION.cff").read_text(encoding="utf-8"), re.M)
    return m.group(1) if m else None


def values(c) -> dict[str, str]:
    check_claims(c)
    v = constants()
    for b in "zx":
        for d in DISTANCES:
            for arm in ARMS:
                k, n = c[d, b, arm]
                v["k_%s%d_%s" % (b, d, arm)] = str(k)
                v["p_%s%d_%s" % (b, d, arm)] = num(k / n) if k >= MIN_ERRORS else "< " + num(wilson(k, n)[1])
            for arm in ARMS[1:]:
                x = ratio(c[d, b, "full"], c[d, b, arm])
                if x:
                    v["r_%s%d_%s" % (b, d, arm)] = num(x[0])
                    v["ri_%s%d_%s" % (b, d, arm)] = "%s to %s" % (num(x[1]), num(x[2]))
        for d in DISTANCES[:-1]:
            for arm in ARMS:
                x = ratio(c[d, b, arm], c[d + 2, b, arm])
                if x:
                    v["s_%s%d_%s" % (b, d, arm)] = num(x[0])
    for b, name in (("z", "Z"), ("x", "X")):
        v["table_p_" + b] = table(
            ["d"] + ["`%s`" % a for a in ARMS], [[str(d)] + [point(c, d, b, a) for a in ARMS] for d in DISTANCES]
        )
    for arm in ARMS[1:]:
        v["table_r_" + arm] = ratio_table(c, arm)
    v["table_sup"] = table(
        ["arm", "basis", "3 to 5", "5 to 7", "7 to 9", "9 to 11"],
        [
            ["`%s`" % a, b.upper()] + [rtext(ratio(c[d, b, a], c[d + 2, b, a])) for d in DISTANCES[:-1]]
            for a in ARMS
            for b in "zx"
        ],
    )
    v["table_counts"] = table(
        ["d", "basis"] + ["`%s`" % a for a in ARMS],
        [
            [str(d), b.upper()] + ["%d / %s" % (c[d, b, a][0], num(c[d, b, a][1])) for a in ARMS]
            for d in DISTANCES
            for b in "zx"
        ],
    )
    v["total_shots"] = format(sum(n for _, n in c.values()), ",")
    v["cx11"], v["cx11_extra"] = str(4 * 11 * 10 * 11), str(2 * 11 * 11 * 10)

    gates = check.gates()
    v["gate_cells"] = str(len(gates))
    v["gate_maxz"] = "%.2f" % max(abs(g["z"]) for g in gates)
    v["gate_fired"] = "%.5f" % max(g["fired_diff"] for g in gates)
    assert max(abs(g["z"]) for g in gates) < 3.5
    v["table_gates"] = table(
        ["gate", "d", "basis", "arm", "ours", "PECOS", "z"],
        [
            [
                g["gate"],
                str(g["d"]),
                g["basis"].upper(),
                "`%s`" % g["arm"],
                str(g["ours"]),
                str(g["pecos"]),
                "%+.2f" % g["z"],
            ]
            for g in gates
        ],
    )
    text = (STUDY / "gates-rerun-2026-12-29.txt").read_text(encoding="utf-8")
    assert "G1 fired: 0 PASS" in text and "FAIL" not in text
    g2 = re.findall(r"^G2 d(\d) (\w) ours (\d+) stim (\d+) z (\S+) PASS", text, re.M)
    assert len(g2) == 4
    v["table_g2"] = table(["d", "basis", "ours", "Stim", "z"], [[d, b.upper(), a, s, z] for d, b, a, s, z in g2])

    number = doi()
    v["status"] = "Report, 29 December 2026." if number else "Draft report, 29 December 2026."
    v["cite"] = ("DOI: [%s](https://doi.org/%s)" % (number, number)) if number else "DOI: not assigned yet."
    return v


def render(cells=None) -> str:
    v = values(load() if cells is None else cells)
    text = (STUDY / "report_template.md").read_text(encoding="utf-8")
    return re.sub(r"\{\{(\w+)\}\}", lambda m: v[m.group(1)], text)


def main() -> int:
    new = render()
    if "--check" in sys.argv[1:]:
        same = OUT.is_file() and OUT.read_text(encoding="utf-8") == new
        print("leakage report: " + ("matches the raw counts" if same else "DOES NOT MATCH the raw counts"))
        return 0 if same else 1
    OUT.write_text(new, encoding="utf-8", newline="\n")
    print("wrote " + OUT.relative_to(ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
