# Leakage study: files and how to check them

The report is [../docs/LEAKAGE-STUDY.md](../docs/LEAKAGE-STUDY.md). The files here are what it rests on. Run the commands
from the top of the source tree. The scripts of the study itself are kept exactly as they were run.

| File | What it is |
|---|---|
| `PREREG.md`, `ADDENDUM-1-*.md`, `ADDENDUM-2-*.md` | The rules, fixed before the main run, and two dated additions. Unchanged. |
| `*.sha256` | Hashes recorded when the rules and scripts were fixed (on our side; no outside time stamp). |
| `common.py` | The model: noise rates, the five arms, the circuits, the decoder graph. |
| `run.py` | The main run. |
| `judge.py`, `MAIN-RESULT-2026-12-28.txt` | Turns the raw counts into the result file. |
| `results-hp/` | Raw counts of the main run: 50 cells, one line per chunk of 1,000,000 shots (seed = 1000 + chunk). |
| `gates.py`, `gates-rerun-2026-12-29.txt` | Gates G1 (noise off) and G2 (against Stim). The output of the first run (26 Dec) was not kept; this is a later rerun of the same script. |
| `g3.py`, `g3ours.py`, `g3_d5_chunks.py`, `g4.py`, `g3*.txt`, `g4*.txt` | Gates G3 and G4 (against PECOS) and both sides' counts. |
| `GATES-RESULT-2026-12-28.txt` | The gate judgement. |
| `report_template.md` | The words of the report; `scripts/leakage_report.py` puts the numbers in. |
| `check.py`, `rerun.py` | Checks, added when the study was packaged. Not part of the fixed rules. |

## Check without sampling (standard library only, seconds)

    python study/check.py

It verifies every recorded hash, runs `judge.py` again and compares with the result file, and recomputes G3 and G4.

## Sample the distance-3 cells again (a few minutes)

    pip install . "stim==1.16.0" "pymatching==2.4.0" "numpy==2.4.6"
    python study/rerun.py

All ten counts must be identical to the first chunk in `results-hp/`.

## Run everything again

`python run.py N` inside `study/`, with N parallel processes of one thread each. It writes to `study/results/` and
resumes if stopped; `judge.py` reads `results-hp/`, so copy or rename to compare. This takes many processor hours.

## Versions
- The engine named in `PREREG.md` (commit f1b47e4 of the development history) is older than this release, which added
  input checks. The distance-3 rerun gives identical counts with the release.
- Versions of Python, Stim, PyMatching and NumPy used for the main run were **not recorded** in the study files and
  cannot be recovered from them. The reruns used Python 3.11.9, Stim 1.16.0, PyMatching 2.4.0 and NumPy 2.4.6.
- The gates G3 and G4 used PECOS 0.11.0.dev0.
