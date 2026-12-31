"""Check the study files. Standard library only; reads, never writes.

1. Every recorded SHA-256 matches.
2. judge.py, run on results-hp/, gives MAIN-RESULT again.
3. Gates G3 and G4 recomputed from the two sides' counts (pass: |z| < 3.5).
"""

import hashlib
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent


def hashes():
    """(name, recorded, actual) for every hash line in the *.sha256 files and the gate result."""
    out = []
    for f in [*sorted(HERE.glob("*.sha256")), HERE / "GATES-RESULT-2026-12-28.txt"]:
        for want, name in re.findall(r"^([0-9a-f]{64}) [ *](\S+)", f.read_text(encoding="utf-8"), re.M):
            out.append((name, want, hashlib.sha256((HERE / name).read_bytes()).hexdigest()))
    return out


def judge():
    """Judge output now and as recorded, line endings ignored."""
    now = subprocess.run([sys.executable, "judge.py"], cwd=HERE, capture_output=True, check=True).stdout
    return now.decode().splitlines(), (HERE / "MAIN-RESULT-2026-12-28.txt").read_text(encoding="utf-8").splitlines()


ROW = re.compile(r"^(ours|pecos) +d(\d) (\w) (\w+) errors (\d+) shots (\d+) fired ([0-9.]+)", re.M)
PIECE = re.compile(r"^pecos d5 (\w) (\w+) (\d+) seed \d+ errors (\d+) shots (\d+) firedsum (\d+) dets (\d+)", re.M)


def gates():
    """One dict per cell of G3 and G4."""

    def rows(name):
        return {
            (int(d), b, a): (int(e), int(n), float(f))
            for _, d, b, a, e, n, f in ROW.findall((HERE / name).read_text(encoding="utf-8"))
        }

    pieces = {}
    for b, a, k, e, n, fired, dets in PIECE.findall((HERE / "g3pecos_d5_chunks.txt").read_text(encoding="utf-8")):
        cell = pieces.setdefault((5, b, a), {})
        assert int(k) not in cell, "piece listed twice"
        cell[int(k)] = (int(e), int(n), int(fired), int(n) * int(dets))
    pecos5 = {}
    for key, cell in pieces.items():
        assert sorted(cell) == list(range(40)), "missing pieces"
        e, n, fired, total = map(sum, zip(*cell.values()))
        pecos5[key] = (e, n, fired / total)

    out = []
    for gate, ours, pecos in (
        ("G3", rows("g3ours.txt"), {**rows("g3pecos.txt"), **pecos5}),
        ("G4", rows("g4ours.txt"), rows("g4pecos.txt")),
    ):
        assert set(ours) == set(pecos), gate + ": the two sides list different cells"
        for key in sorted(ours):
            (a, n, fa), (b, m, fb) = ours[key], pecos[key]
            assert n == m
            p = (a + b) / (2 * n)
            z = (a - b) / n / (2 * p * (1 - p) / n) ** 0.5
            out.append(
                dict(
                    gate=gate,
                    d=key[0],
                    basis=key[1],
                    arm=key[2],
                    ours=a,
                    pecos=b,
                    shots=n,
                    z=z,
                    fired_diff=abs(fa - fb),
                )
            )
    return out


def main():
    h = hashes()
    bad = [n for n, want, got in h if want != got]
    print("hashes: %d checked, %s" % (len(h), "all match" if not bad else "MISMATCH " + ", ".join(bad)))
    now, recorded = judge()
    print("judge:  %d lines, %s" % (len(now), "equal to MAIN-RESULT" if now == recorded else "DIFFERENT"))
    g = gates()
    for c in g:
        print(
            "%(gate)s d%(d)d %(basis)s %(arm)-15s ours %(ours)5d pecos %(pecos)5d z %(z)+.2f fired diff %(fired_diff).5f"
            % c
        )
    worst = max(abs(c["z"]) for c in g)
    print(
        "gates:  %d cells, largest |z| %.2f, largest fired difference %.5f, %s"
        % (len(g), worst, max(c["fired_diff"] for c in g), "PASS" if worst < 3.5 else "FAIL")
    )
    return 1 if bad or now != recorded or worst >= 3.5 else 0


if __name__ == "__main__":
    raise SystemExit(main())
