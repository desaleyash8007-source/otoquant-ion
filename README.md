<a href="https://www.otoquant.com"><img src="docs/brand/icon.svg" width="96" alt="OtoQuant Labs logo"></a>

# OtoQuant Ion

By [OtoQuant Labs](https://www.otoquant.com)

DOI: [10.5281/zenodo.25762083](https://doi.org/10.5281/zenodo.25762083)

**A fast simulator for trapped-ion quantum computer noise.** It samples measurement records of Clifford circuits, with the errors ion-trap machines have and plain Pauli simulators leave out: gates that are lost when an ion emits a photon, ions that leak out of the qubit and come back, crosstalk from measurement and reset, and memory errors.

The noise model follows the documented Quantinuum-style model with the semantics of [PECOS](https://github.com/PECOS-packages/PECOS). The engine is written in Rust and used from Python.

It has not been validated against a real device: accuracy here means agreement with other simulators.

## Install

No prebuilt packages have been published. Install from source. You need Python 3.11 or newer, Rust, and a C linker (on Windows, the Visual Studio Build Tools):

```
pip install .
```

The tests pass with Python 3.11 to 3.14 on Windows and Linux (x86-64) and on macOS 15 (Intel and Apple processors); see the [test runs](https://github.com/desaleyash8007-source/otoquant-ion/actions). Speed was measured only on Windows and Linux with Intel processors. Linux and Windows on ARM have not been tested. On processors without AVX2 a slower code path is used.

`rust-toolchain.toml` selects Rust 1.96.0, the compiler used for the Windows speed results; with [rustup](https://rustup.rs) it is installed for you. With Rust 1.100.0 one circuit (surf5cx, Pauli noise) ran about 15 % slower.

## Use

```python
import json
import otoquant_ion as oi

circuit = """
OPENQASM 2.0;
include "qelib1.inc";
qreg q[3];
creg c[3];
h q[0];
cx q[0],q[1];
cx q[1],q[2];
measure q -> c;
"""

noise = {
    "p1": 2.7e-5, "p2": 1.93e-3,                               # chance of a fault per 1- and 2-qubit gate
    "p1_emission_ratio": 0.3, "p2_emission_ratio": 0.38,       # share of faults that remove the gate
    "p_meas_0": 9e-4, "p_meas_1": 2.2e-3,                      # readout flips
}

sampler = oi.Sampler(circuit, json.dumps(noise))
records = sampler.sample(1_000_000, seed=1)                    # uint8 array, one row per shot
packed = sampler.sample(1_000_000, seed=1, packed=True)        # the same shots, 8 readouts per byte
```

`records` has one row per shot and one column per classical bit, in the order the `creg` lines declare them. A bit that is never written stays 0.

The same seed gives the same shots, whatever the number of threads. `RAYON_NUM_THREADS`, set before the first call, limits the number of threads. A `Sampler` can be shared between threads; in a forked process, make a new one. Ctrl+C takes effect when the running `sample` call returns, so split very long runs into several calls with different seeds.

### Circuits
OpenQASM 2 with `h x y z s sdg rx ry rz cx zz rzz measure reset barrier`. Angles must be multiples of pi/2, except that `zz` is the native exp(-i pi/4 ZZ). Anything else is refused with an error. `include` lines are ignored, the gates are built in. At most 16,384 qubits.

### Noise settings (JSON, all optional)
| Group | Keys |
|---|---|
| Gates | `p1` `p2` (or `average_p1` `average_p2`), `p1_pauli_model` `p2_pauli_model`, `angle_a` `angle_b` `angle_c` `angle_d` `angle_power`, `noiseless_gate` |
| Emission (gate removed) | `p1_emission_ratio` `p2_emission_ratio`, `p1_emission_model` `p2_emission_model` (letter `L` = leak) |
| Leakage | `p1_seepage_prob` `p2_seepage_prob` (or `seepage_prob`), `prep_leak_ratio`, `leakage_scale`, `leak2depolar` |
| Preparation and readout | `p_prep`, `p_meas_0`, `p_meas_1` |
| Memory | `idle_after_2q_linear_p` `idle_after_2q_linear_axes`, `idle_after_2q_sin2_p` `idle_after_2q_sin2_axes`, `idle_round_p` `max_2q_per_round` |
| Crosstalk | `meas_crosstalk_p`, `meas_crosstalk_model` `meas_crosstalk_batch` `meas_crosstalk_prepared`, `prep_crosstalk_p` |
| Scales | `scale` and `p1_` `p2_` `meas_` `prep_` `emission_` `idle_` `xtalk_scale` |
| Reference routes, for checks | `exact_emission_shots`, `exact_leak_shots`, `certificate`, `algebraic_reference`, `parity_route` |

Chances are between 0 and 1 (also after scaling), weights are 0 or more; anything else raises `ValueError`. One exception, as in PECOS: `prep_leak_ratio`, `p1_emission_ratio` and `p2_emission_ratio` are capped at 1 after scaling. A circuit and noise model that together would need too much memory (about 24,000 errors per shot, or 67 million crosstalk pairs) also raise `ValueError`. Error models are objects of weights, `{"X": 1, "Z": 2}` for one qubit and `{"IX": 1, "ZZ": 2}` for two; they are divided by their sum. `meas_crosstalk_model` uses `"0->0"`, `"0->1"`, `"0->L"`, `"1->0"`, `"1->1"`, `"1->L"`, with sum 1 for each start state. Axes use the letters `X Y Z L`, for example `{"Z": 0.9, "L": 0.1}`; the linear ones must sum to 1.

Not supported: non-Clifford gates, coherent errors, classical control. For those use a state-vector or near-Clifford simulator.

## Speed

One thread, 9 circuits (rotated surface codes of distance 3 to 11 with CX and with native ZZ gates, and one 56-qubit memory circuit), same circuit, same noise and same kind of output for both tools. Ratio = our median rate / the other tool's median rate, 5 runs each.

| Against | Noise | Circuits | Smallest | Largest |
|---|---|---|---|---|
| qliff 1.0.0, packed records | Pauli | 9 | 1.21 | 1.97 |
| Ellis 0.2.0, its frame method | leakage | 5 | 1.28 | 2.49 |
| Clifft 0.15.0 | Pauli | 9 | 2.11 | 5.95 |
| Ellis 0.2.0 | Pauli | 9 | 2.21 | 4.37 |
| qliff 1.0.0, packed records | leakage | 4 | 3.91 | 16.5 |
| Stim 1.16.0, built from source with AVX2 | Pauli | 9 | 4.76 | 11.2 |
| Stim 1.16.0, official wheel (SSE2) | Pauli | 9 | 5.76 | 12.4 |
| PECOS dev 5491e42d | full model | 9 | 2,827 | 6,663 |

Read these with [docs/NOTE.md](docs/NOTE.md): it has the rules, the machines, the rows whose size was unstable, and what was not tested. Raw rates are in [results/](results/) and the rules, fixed before the race, in [bench/rules/](bench/rules/). `python bench/check.py` recomputes every ratio and table line from the raw rates; it times nothing. PECOS runs every shot, gate by gate, through a stabilizer simulator, which is general but slow, so that row compares a special method with a general one. Different rows come from two different machines and must not be combined.

### Newer races, 30 and 31 December 2026
In the table above every tool got one call for all shots. Several tools, Stim most of all, are faster in smaller batches. We therefore raced release 0.1.0 again with every tool, ours included, at the fastest batch size we found for it. One thread, packed records, one machine unless the line says "second laptop" (Intel i5-1334U; the second is an i7-12650H), Linux in WSL2 and Windows separately. Closest results first:

| System | Against | Noise | Circuits | Smallest | Largest |
|---|---|---|---|---|---|
| Linux | Ellis 0.2.0 | leakage | 5 | 1.08 (surf7cx) | 2.24 (surf3cx) |
| Linux, second laptop | qliff 1.0.0 | Pauli | 9 | 1.10 (surf11cx) | 2.08 (surf5szz) |
| Windows | qliff 1.0.0 | Pauli | 9 | 1.17 (surf11cx) | 1.98 (surf5szz) |
| Windows, second laptop | qliff 1.0.0 | Pauli | 9 | 1.17 (surf11cx) | 2.00 (surf7szz) |
| Linux | qliff 1.0.0 | Pauli | 9 | 1.19 (surf11cx) | 2.06 (surf5szz) |
| Linux | Clifft main a98ccab | Pauli | 9 | 1.52 (surf3cx) | 6.17 (MEM_RB56_L32) |
| Linux | Clifft 0.15.0 | Pauli | 9 | 1.61 (surf3cx) | 5.99 (MEM_RB56_L32) |
| Linux | Stim main ffe0d04, built for the processor | Pauli | 9 | 1.86 (surf11szz) | 3.51 (surf3cx) |
| Linux | Ellis 0.2.0 | Pauli | 9 | 2.07 (surf11cx) | 4.80 (MEM_RB56_L32) |
| Windows | Clifft 0.15.0 | Pauli | 9 | 2.12 (surf3cx) | 6.17 (MEM_RB56_L32) |
| Windows | qliff 1.0.0 | leakage | 4 | 3.85 (surf3cx) | 16.9 (surf11cx) |
| Linux | Stim 1.16.0, built for the processor | Pauli | 9 | 3.85 (MEM_RB56_L32) | 6.30 (surf5cx) |
| Linux | qliff 1.0.0 | leakage | 4 | 3.97 (surf3cx) | 17.7 (surf11cx) |
| Windows | deltakit-stim 0.2.7 | Pauli | 9 | 4.76 (MEM_RB56_L32) | 19.0 (surf11szz) |
| Linux | Clifft 0.15.0 | leakage | 9 | 5.19 (MEM_RB56_L32) | 1,128 (surf11cx) |
| Windows | Stim 1.16.0, official wheel | Pauli | 9 | 5.70 (MEM_RB56_L32) | 11.9 (surf7cx) |
| Linux | deltakit-stim 0.2.7 | Pauli | 9 | 7.62 (MEM_RB56_L32) | 24.5 (surf11szz) |
| Linux | SymFT 2026.10.8 | Pauli | 9 | 7.91 (MEM_RB56_L32) | 24.9 (surf5cx) |

**Correction, 31 December 2026.** The first version of docs/NOTE.md, which is also the one on Zenodo, gave ratios of 7.36 to 431,487 against Clifft with leakage. We had run Clifft with `execution="auto"` and had not tried `execution="online"`, which is far faster on most of these circuits. Those rows were unfair to Clifft and are withdrawn. The Clifft leakage line in the table replaces them. It was raced on 31 December under its own rule, [RULE-CLIFFT-LEAK-2026-12-31.md](bench/rules/RULE-CLIFFT-LEAK-2026-12-31.md), and there Clifft returned one byte per readout, its only form for this.

Where the older table and this one differ, use this one. Our lead over Ellis with leakage goes down to 1.08, and the lead over Stim is smaller than in the table above. Ours was the faster in all 148 comparisons that ran. Two did not run (qliff with leakage on the memory circuit, once per system), because of a fault in our adapter and not in qliff. One size is unstable: Stim 1.16.0 built for the processor on surf11szz. Do not combine ratios from different systems.

The rule for the lines of 30 December was written before that race: [RULE-V2-2026-12-30.md](bench/rules/RULE-V2-2026-12-30.md). It also records that in quick, noisy trials on another laptop (Intel i7-12650H, WSL2) qliff was faster than ours on the two largest circuits, at 0.70 to 0.87. We raced that again on the same laptop under its own rule, [RULE-QLIFF-RECHECK-2026-12-31.md](bench/rules/RULE-QLIFF-RECHECK-2026-12-31.md): ours was the faster on all nine circuits, on Windows and on Linux, by 1.10 to 2.08. The trials did not hold up.

## Leakage study
[docs/LEAKAGE-STUDY.md](docs/LEAKAGE-STUDY.md) uses this software to simulate surface codes of distance 3 to 11 with emission and leakage, in a noise model built from published component rates. It is a demonstration inside one model, not a comparison with a machine. Raw counts, rules fixed in advance and check scripts are in [study/](study/).

## Checks

```
cargo test --release
pip install ".[test]"
pytest
```

The figures of the study are drawn by `scripts/leakage_charts.py` (needs matplotlib). Its tables and numbers are written by `scripts/leakage_report.py`. `scripts/build_pdf.py` makes PDFs of the report and the note (needs `markdown` and Chrome or Edge).

`oi.replay_check` rebuilds shots one by one in a stabilizer tableau with the same errors and compares every outcome that is fixed by the circuit. The tests also contain controls: damaged inputs that must be caught.

## Credit
The fast method builds on published ideas: Pauli frames and detector error models from **Stim**, the condition for a masked frame to be exact from **Ellis**, per-pattern references from **QuasiStim**, and the noise model from **PECOS**. See [NOTICE](NOTICE).

## Licence and citation
OtoQuant Source Licence 1.0, see [LICENSE](LICENSE). The source is available and free to use, also in business, but this is not an OSI open source licence. In short:
- Give the credit line in products, services, publications and shared data: *Uses OtoQuant Ion by Yash Desale, OtoQuant Labs, https://doi.org/10.5281/zenodo.25762083*.
- AI tools may help you build on it only if that credit stays in the work. Training AI models on the code is not allowed. Training models, such as decoders, on simulated data is allowed, with credit.

Parts that come from other projects keep their own licences, see [NOTICE](NOTICE). To cite, see [CITATION.cff](CITATION.cff).
