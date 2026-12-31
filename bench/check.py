# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Check the speed figures against the raw timings. Standard library only; reads, never writes.

  1. The race rules and the circuits are the files that were hashed before the race (rules/RACED.sha256).
  2. Every ratio and verdict in ../results follows from the raw rates by the rule in rules/PASS-RULE-RACE25.md.
  3. The speed tables in ../README.md and ../docs/NOTE.md print those ratios.
  4. The same for the newer races of 30 and 31 December 2026 (rules/RULE-V2-2026-12-30.md,
     RULE-CLIFFT-LEAK-2026-12-31.md and RULE-QLIFF-RECHECK-2026-12-31.md) and their table in ../README.md.

It does not time anything: it shows that the tables match the timings we recorded, not that another machine gives the same.
"""

import hashlib
import json
import pathlib
import re
from statistics import median

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
# how the tables name a rival: tool in the results, and for Ellis on leakage the route it chose
NAMES = {
    "qliff 1.0.0, packed records": "qliff",
    "qliff 1.0.0, one byte per bit": "qliff_u8",
    "Clifft 0.15.0": "clifft",
    "Ellis 0.2.0": "ellis",
    "Ellis 0.2.0 (its frame method)": "ellis frame",
    "Ellis 0.2.0, its frame method": "ellis frame",
    "Ellis 0.2.0 (handed to Clifft)": "ellis clifft",
    "Stim 1.16.0, official wheel": "stim",
    "Stim 1.16.0, official wheel (SSE2)": "stim",
    "Stim 1.16.0, built from source with AVX2": "stim native",
    "PECOS dev 5491e42d": "pecos",
}
NOISE = {"leakage": "leak", "full model": "full"}
NEWER = {
    "qliff 1.0.0": "qliff",
    "Ellis 0.2.0": "ellis",
    "Clifft 0.15.0": "clifft",
    "Clifft main a98ccab": "clifft_main",
    "Stim 1.16.0, official wheel": "stim",
    "Stim 1.16.0, built for the processor": "stimn_v1160",
    "Stim main ffe0d04, built for the processor": "stimn_main",
    "deltakit-stim 0.2.7": "dk",
    "SymFT 2026.10.8": "symft",
}


def load():
    return (
        json.loads((ROOT / "results" / "race-2026-12-26.json").read_text(encoding="utf-8")),
        json.loads((ROOT / "results" / "stim-source-build-2026-12-26.json").read_text(encoding="utf-8")),
    )


def hashes():
    """Names of files that differ from the recorded hashes, and how many were compared."""
    lines = (HERE / "rules" / "RACED.sha256").read_text(encoding="utf-8").splitlines()
    pairs = [line.split() for line in lines if line.strip()]
    return [n for want, n in pairs if hashlib.sha256((HERE / n).read_bytes()).hexdigest() != want], len(pairs)


def judge(ours, other):
    ratio = median(ours) / median(other)
    word = "FASTER" if min(ours) > max(other) else "SLOWER" if max(ours) < min(other) else "ABOUT EQUAL"
    unstable = any((max(x) - min(x)) / median(x) > 0.20 for x in (ours, other))
    return ratio, word + (", size unstable" if unstable else "")


def rows(race, extra):
    """(what, circuit, noise, threads, ratio, verdict, recorded ratio, recorded verdict)"""
    out = []
    for r in race:
        name = r["rival"]
        if name == "ellis" and r["noise"] == "leak":
            name += " frame" if r["rival_route"].startswith("frame") else " clifft"
        out.append(
            (name, r["circuit"], r["noise"], r["threads"], *judge(r["ours"], r["rival_runs"]), r["ratio"], r["verdict"])
        )
    for r in extra:
        for key, name in (("native", "stim native"), ("wheel", "stim wheel, second machine")):
            out.append(
                (
                    name,
                    r["circuit"],
                    "pauli",
                    1,
                    *judge(r["raw"]["ours"], r["raw"][key]),
                    r["vs_" + key]["ratio"],
                    r["vs_" + key]["verdict"],
                )
            )
    return out


def tables(all_rows):
    """Problems found in the printed tables, and how many table lines were compared."""
    groups = {}
    for name, circuit, noise, threads, ratio, *_ in all_rows:
        groups.setdefault((name, noise, threads), []).append((ratio, circuit))
    bad, seen = [], 0

    def same(text, value):
        number = re.match(r"[\d,.]+", text).group().rstrip(",.").replace(",", "")
        digits = len(number.partition(".")[2])
        return abs(float(number) - value) <= 0.5 * 10**-digits + 1e-9

    for doc in ("README.md", "docs/NOTE.md"):
        for line in (ROOT / doc).read_text(encoding="utf-8").splitlines():
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if not line.startswith("|") or cells[0] not in NAMES:
                continue
            seen += 1
            noise = NOISE.get(cells[1].lower(), cells[1].lower())
            threads, count, low, high = (int(cells[2]), *cells[3:]) if len(cells) == 6 else (1, *cells[2:])
            found = sorted(groups.get((NAMES[cells[0]], noise, threads), []))
            ok = found and len(found) == int(count) and same(low, found[0][0]) and same(high, found[-1][0])
            for text, end in ((low, 0), (high, -1)):  # the note also names the circuit
                ok = ok and ("(" not in text or found[end][1] in text)
            if not ok:
                bad.append("%s: %s" % (doc, line))
    return bad, seen


def load_newer():
    return [
        row
        for name in ("30-linux", "30-windows", "31-linux-clifft-leakage", "31-second-laptop-qliff")
        for row in json.loads((ROOT / "results" / ("race-2026-12-%s.json" % name)).read_text(encoding="utf-8"))
    ]


def newer(race):
    """The newer races: problems, compared rows as (row, verdict), rows not tested, table lines compared."""
    bad, done, skipped, groups = [], [], [], {}
    for r in race:
        if r["verdict"] == "NOT TESTED":
            skipped.append(r)
            continue
        ratio, word = judge(r["ours"], r["rival_runs"])
        if abs(ratio / r["ratio"] - 1) > 1e-9 or word != r["verdict"]:
            bad.append("%(system)s %(rival)s %(circuit)s %(noise)s: recorded %(ratio).4g %(verdict)s" % r)
        done.append((r, word))
        groups.setdefault((r["system"], r["rival"], r["noise"]), []).append((ratio, r["circuit"]))
    seen = set()
    for line in (ROOT / "README.md").read_text(encoding="utf-8").splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if not line.startswith("|") or not cells[0].startswith(("Linux", "Windows")):
            continue
        key = (cells[0], NEWER.get(cells[1]), NOISE.get(cells[2].lower(), cells[2].lower()))
        found = sorted(groups.get(key, []))
        ok = found and key not in seen and len(found) == int(cells[3])
        for text, end in ((cells[4], 0), (cells[5], -1)):
            number = text.split()[0].replace(",", "")
            digits = len(number.partition(".")[2])
            ok = ok and abs(float(number) - found[end][0]) <= 0.5 * 10**-digits + 1e-9 and found[end][1] in text
        seen.add(key)
        if not ok:
            bad.append("README.md: " + line)
    bad += ["README.md: no line for %s %s %s" % key for key in groups if key not in seen]
    return bad, done, skipped, len(seen)


def problems(race, extra):
    all_rows = rows(race, extra)
    bad = [
        "%s %s %s: recorded %.4g %s, from the raw rates %.4g %s" % (r[0], r[1], r[2], r[6], r[7], r[4], r[5])
        for r in all_rows
        if abs(r[4] / r[6] - 1) > 1e-9 or r[5] != r[7]
    ]
    table_bad, seen = tables(all_rows)
    return bad + table_bad, all_rows, seen


def main():
    changed, count = hashes()
    print(
        "rules and circuits: %d files, %s"
        % (count, "all as hashed" if not changed else "CHANGED " + ", ".join(changed))
    )
    bad, all_rows, seen = problems(*load())
    faster = sum(r[5].startswith("FASTER") for r in all_rows)
    print(
        "raw timings: %d rows, %d read FASTER, %d of them with an unstable size"
        % (len(all_rows), faster, sum("unstable" in r[5] for r in all_rows))
    )
    print("tables: %d lines compared" % seen)
    newer_bad, done, skipped, lines = newer(load_newer())
    bad += newer_bad
    print(
        "newer race: %d rows, %d read FASTER, %d not tested, %d table lines compared"
        % (len(done), sum(w.startswith("FASTER") for _, w in done), len(skipped), lines)
    )
    for b in bad:
        print("PROBLEM " + b)
    print("FAIL" if bad or changed else "PASS")
    return 1 if bad or changed else 0


if __name__ == "__main__":
    raise SystemExit(main())
