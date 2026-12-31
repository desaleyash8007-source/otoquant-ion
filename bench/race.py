# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""The race: race.py SET select|gate|race

SET is main (every tool but Ellis) or ellis (Linux). SET.json holds the Python of each tool, see README.md.
  select   find the fastest of PECOS's four set-ups for every circuit
  gate     compare the records of both tools on every row; a row that fails is not raced
  race     time the rows; resumes after the last finished row
"""

import json
import os
import subprocess
import sys
import time
from pathlib import Path
from statistics import median

from scipy.stats import norm

from agree import compare, load
from rows import rows

HERE = Path(__file__).resolve().parent
SECONDS = 5  # call time of one run
PAIRS = 5  # runs per tool and row
TIME_LIMIT = 1800  # seconds, one process
GATE_LEVEL = 1e-4  # two-sided, before the Bonferroni correction
PAIR_DISTANCES = (8, 24)
PECOS_SETUPS = (
    "pecos_stabilizer_build",
    "pecos_stabilizer_fresh",
    "pecos_sparse_stab_build",
    "pecos_sparse_stab_fresh",
)


def read_json(path, default=None):
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() or default is None else default


def write_json(path, value):
    path.write_text(json.dumps(value, indent=1), encoding="utf-8")


class Race:
    def __init__(self, which, mode):
        self.which = which
        self.python = read_json(HERE / f"{which}.json")
        self.out = HERE / f"out-{which}"
        self.out.mkdir(exist_ok=True)
        self.log = self.out / f"{mode}.log"
        self.rows = rows(which)

    def say(self, *words):
        line = time.strftime("%H:%M:%S ") + " ".join(map(str, words))
        print(line, flush=True)
        with self.log.open("a", encoding="utf-8") as f:
            f.write(line + "\n")

    def worker(self, mode, tool, circuit, noise, seed, out, amount, threads):
        """Run worker.py in a fresh process; returns its JSON line, or {"error": ...}."""
        python = self.python["pecos" if tool.startswith("pecos") else "main"]
        env = dict(
            os.environ, RACE_THREADS=str(threads), RACE_PIN="1" if threads == 1 else "0", PYTHONDONTWRITEBYTECODE="1"
        )
        command = [python, str(HERE / "worker.py"), mode, tool, circuit, noise, str(seed), str(out), str(amount)]
        try:
            done = subprocess.run(command, capture_output=True, text=True, env=env, timeout=TIME_LIMIT)
        except subprocess.TimeoutExpired:
            return dict(error=f"timeout {TIME_LIMIT}s")
        for line in reversed(done.stdout.splitlines()):
            if line.startswith("{"):
                return json.loads(line)
        return dict(error=(done.stdout + done.stderr)[-1500:])

    # ---- select

    def select(self):
        best = {}
        for circuit in dict.fromkeys(row[3] for row in self.rows if row[2] == "pecos"):
            rate = {}
            for tool in PECOS_SETUPS:
                run = self.worker("time", tool, circuit, "full", 5, self.out / f"sel-{tool}-{circuit}.json", 2, 1)
                rate[tool] = run.get("rate", 0)
                self.say(circuit, tool, f"{rate[tool]:.4g}/s", run.get("error", "")[-300:])
            best[circuit] = max(rate, key=rate.get) if max(rate.values()) > 0 else None
        write_json(self.out / "pecos-best.json", best)
        self.say("BEST", best)

    def use_selection(self):
        """Put the chosen PECOS set-up into the rows."""
        best = read_json(self.out / "pecos-best.json", {})
        for circuit in dict.fromkeys(row[3] for row in self.rows if row[2] == "pecos" and not best.get(row[3])):
            self.say("SKIPPED: no PECOS choice for", circuit, "(run select first; it needs a working PECOS)")
        kept = [row for row in self.rows if row[2] != "pecos" or best.get(row[3])]
        self.rows = [
            (leg, ours, best[c] if rival == "pecos" else rival, c, *rest) for leg, ours, rival, c, *rest in kept
        ]

    # ---- gate

    def records(self, tool, circuit, noise, seed, shots):
        path = self.out / f"bits-{tool}-{circuit}-{noise}-{seed}.npy"
        return path, self.worker("bits", tool, circuit, noise, seed, path, shots, 4)

    def distance(self, path_a, path_b, circuit):
        """Largest |z| between two record files, its limit, and the number of statistics."""
        bits = len(read_json(HERE / "circuits" / f"{circuit}.json")["cbits"])
        largest, count = compare(load(path_a, bits), load(path_b, bits), PAIR_DISTANCES)
        return largest, float(norm.isf(GATE_LEVEL / 2 / count)), count

    def gate(self):
        results = read_json(self.out / "gate.json", [])
        seen = {tuple(result[:4]) for result in results}
        for number, (leg, ours, rival, circuit, noise, _, shots) in enumerate(self.rows):
            row = (leg, rival, circuit, noise)
            if not shots or row in seen:
                continue
            path_a, run_a = self.records(ours, circuit, noise, 1000 + number, shots)
            path_b, run_b = self.records(rival, circuit, noise, 2000 + number, shots)
            if "error" in run_a or "error" in run_b:
                verdict = "ERROR"
                self.say("GATE", *row, verdict, run_a.get("error", "")[-300:], run_b.get("error", "")[-500:])
            else:
                largest, limit, count = self.distance(path_a, path_b, circuit)
                verdict = "PASS" if largest <= limit else "FAIL"
                self.say("GATE", *row, shots, f"max|z| {largest:.2f} limit {limit:.2f} over {count}", verdict)
                path_a.unlink()
                path_b.unlink()
            results.append((*row, verdict))
            write_json(self.out / "gate.json", results)
        self.control()
        self.say("GATE DONE", sum(result[4] == "PASS" for result in results), "of", len(results))

    def control(self):
        """Positive control: our leakage records against a rival's records without leakage must be told apart."""
        circuit, rival = "surf3cx", "ellis" if self.which == "ellis" else "stim"
        path_a, _ = self.records("q", circuit, "leak", 7, 200_000)
        path_b, _ = self.records(rival, circuit, "pauli", 8, 200_000)
        largest, limit, count = self.distance(path_a, path_b, circuit)
        caught = largest > limit
        self.say("CONTROL", f"max|z| {largest:.2f} over {count}", "CAUGHT" if caught else "NOT CAUGHT")
        write_json(self.out / "control.json", caught)

    # ---- race

    def race(self):
        if read_json(self.out / "control.json") is not True:
            self.say("CONTROL NOT CAUGHT: no race")
            return 3
        gate = {tuple(result[:4]): result[4] for result in read_json(self.out / "gate.json")}
        # leg E (12 threads) has the models of legs A and C and uses their gate
        gate.update({("E", *row[1:]): verdict for row, verdict in gate.items() if row[0] in ("A", "C")})
        results = read_json(self.out / "race.json", [])
        done = {result["row"] for result in results}
        if done:
            self.say("RESUME after", len(done), "rows")
        for number, row in enumerate(self.rows):
            if number not in done:
                results.append(self.race_row(number, row, gate))
                write_json(self.out / "race.json", results)
        verdicts = [result["verdict"] for result in results]
        self.say("RACE DONE", {verdict: verdicts.count(verdict) for verdict in sorted(set(verdicts))})
        return 0

    def race_row(self, number, row, gate):
        leg, ours, rival, circuit, noise, threads, _ = row
        result = dict(row=number, leg=leg, rival=rival, circuit=circuit, noise=noise, threads=threads)
        label = ("RACE", leg, rival, circuit, noise)
        passed = gate.get((leg, rival, circuit, noise))
        if passed != "PASS":
            self.say(*label, "SKIPPED: gate", passed)
            return dict(result, verdict="NO GATE")

        rate, setup, info = {ours: [], rival: []}, {ours: [], rival: []}, {}
        for pair in range(PAIRS):
            for tool in (ours, rival) if pair % 2 == 0 else (rival, ours):
                path = self.out / f"t-{number:02d}-{leg}-{tool}-{circuit}-{noise}-{threads}-{pair}.json"
                run = self.worker("time", tool, circuit, noise, 3000 + 100 * number + pair, path, SECONDS, threads)
                if "rate" not in run:
                    error = f"{tool}: {run.get('error', '')[-400:]}"
                    self.say(*label, "ERROR", error)
                    return dict(result, verdict="ERROR", error=error)
                rate[tool].append(run["rate"])
                setup[tool].append(run["setup_s"])
                info[tool] = run["info"][:160]

        middle = {tool: median(rate[tool]) for tool in rate}
        spread = [(max(rate[tool]) - min(rate[tool])) / middle[tool] for tool in (ours, rival)]
        if min(rate[ours]) > max(rate[rival]):
            verdict = "FASTER"
        elif max(rate[ours]) < min(rate[rival]):
            verdict = "SLOWER"
        else:
            verdict = "ABOUT EQUAL"
        if max(spread) > 0.2:
            verdict += ", size unstable"
        ratio = middle[ours] / middle[rival]
        speeds = f"ours {middle[ours]:.4g}/s rival {middle[rival]:.4g}/s | x{ratio:.2f}"
        self.say(*label, f"threads {threads} | {speeds} {verdict} | spread {spread[0]:.2f} {spread[1]:.2f}")
        return dict(
            result,
            ours=ours,
            ours_rate=middle[ours],
            rival_rate=middle[rival],
            ratio=ratio,
            spread=spread,
            verdict=verdict,
            setup=[median(setup[ours]), median(setup[rival])],
            info=info,
            raw=rate,
        )


def main(argv):
    if len(argv) != 2 or argv[0] not in ("main", "ellis") or argv[1] not in ("select", "gate", "race"):
        raise SystemExit(__doc__)
    race = Race(*argv)
    if argv[1] == "select":
        return race.select()
    race.use_selection()
    return race.gate() if argv[1] == "gate" else race.race()


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
