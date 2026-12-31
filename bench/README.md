# Race harness
The scripts behind the results in `../results`. They were rewritten for reading after the race; the rows, noise models and noisy circuits are the same, two circuits are left out (see `../docs/NOTE.md`), and the settings of our own machines are taken out.

1. Install this package, the other tools, scipy and numpy. PECOS needs its own environment.
2. Write `main.json` in this folder: `{"main": "path/to/python", "pecos": "path/to/python"}`. For the Ellis rows (Linux): `ellis.json`, only `main`.
3. `python race.py main select`, then `gate`, then `race`. For Ellis: `python race.py ellis gate`, then `race`.

`tools.py` shows exactly how the same circuit and noise are given to every tool.
On Windows, `RACE_CPU_MASK` holds one-thread runs on chosen logical processors. Our runs used `0xF`, the performance cores of the i5-1334U. Without it nothing is pinned.

The rewritten adapters gave the same records as the raced ones at the same seeds for this package, Stim, Clifft, qliff and Ellis, and make the same calls to PECOS. A short run of six rows passed the gate and the control. The full race was not repeated with the rewritten scripts.

`rules/` holds the rules of the race and of the extra Stim test, unchanged, and the hashes of the rules and circuits as they were raced. They name 11 circuits; the two we may not redistribute are left out. `python check.py` compares the files with the hashes and recomputes the published ratios and tables from the raw rates. It times nothing.
