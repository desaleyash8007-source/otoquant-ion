# Leakage in a trapped-ion surface code: a simulation study

Yash Desale, OtoQuant Labs

Report, 29 December 2026. Part of OtoQuant Ion 0.1.0, which is source available under its own licence. DOI: [10.5281/zenodo.25762083](https://doi.org/10.5281/zenodo.25762083)

## In short

**The problem.** A quantum computer protects information by spreading it over many physical qubits, in an *error-correcting code*. A larger code (larger *distance*, d) should fail less often. An ion used as a qubit can do something a textbook error cannot: it can **leak**, that is, drop into an internal state that is neither 0 nor 1. A leaked qubit stays broken until it is reset, and the gates that touch it do nothing.

**What we did.** We simulated the surface code, a standard error-correcting code, under a noise model built from published component error rates of the Quantinuum Helios machine plus stated assumptions. We ran it five ways, switching leakage terms on and off, at d = 3, 5, 7, 9 and 11, and counted how often the protected information was lost (the *logical error rate*). The software that reads the error signals (the *decoder*) was not told which qubits had leaked.

**What we found, inside this model.**

- The test is run twice, protecting a 0-or-1 value (*Z basis*) and a plus-or-minus value (*X basis*). In the comparison model, *Pauli-only*, there are no emissions or leaks, and all memory error is turned into one ordinary kind of error (a phase flip, which mostly disturbs the X basis).
- In the Z basis the full model fails more often than the Pauli-only one: 2.89 times as often at d = 3 (95 % interval 2.52 to 3.31) and 110 times at d = 9 (70.7 to 173; the smaller side rests on 21 errors).
- In the X basis the same comparison shows **no resolved difference at d = 3 and d = 5**, and 11.2 times (9.15 to 13.7) at d = 11.
- That comparison also changes the kind of memory error. A closer one keeps everything and turns only each leak into a random ordinary error. Against it the full model fails more often in every case with enough errors to compare: at d = 3, 1.67 times (1.49 to 1.87) in the Z basis and 1.69 times (1.54 to 1.86) in the X basis; 30.1 times (23.3 to 39) at d = 9 in Z, and 67.3 times (45.1 to 100, on 27 errors) at d = 11 in X.
- A simple reset of the data qubits between rounds **makes things worse at small distance** and better at large distance (from d = 7 in the Z basis, at d = 11 in the X basis; d = 9 in the X basis is not resolved). It costs extra qubits and gates.

**What this is not.** It is a demonstration, not a discovery: that leakage harms trapped-ion surface codes is already known (see Prior work). In this model a skipped gate does not damage the partner qubit, a leaked qubit never returns by itself (no seepage), and the results are **not a prediction for Helios**, which does not run these circuits. Nothing here was compared with a real device.

![Logical error rate against code distance for the five arms, both bases](figures/logical-error.png)

*Logical error rate per shot (d rounds) against distance. Bars are 95 % intervals. A hollow triangle is an upper bound: fewer than 20 errors were seen. In this model a skipped gate does not damage the partner, there is no seepage, and this is not a prediction for Helios.*

## 1. Question

In a Quantinuum-style noise model with gate emission, gate leakage and transport (memory) leakage, how does the logical error rate change at d = 3 to 11 when these terms are switched off or replaced, with a decoder that does not see leakage? And what does one swap-style reset gadget change?

## 2. Model

### 2.1 Rates

| Quantity | Value in the model | From |
| --- | --- | --- |
| 1-qubit gate: average infidelity | 2.5e-05 | Helios paper |
| 1-qubit gate: total fault chance (1.5 x infidelity) | 3.75e-05 | conversion |
| 1-qubit gate: leak chance | 1.12e-05 | Helios paper |
| 2-qubit gate: average infidelity | 0.00079 | Helios paper |
| 2-qubit gate: total fault chance (1.25 x infidelity) | 0.000988 | conversion |
| 2-qubit gate: leak chance (the pair together) | 0.00024 | Helios paper |
| Readout flip, 0 read as 1 / 1 read as 0 | 0.0008 / 0.00016 | Helios paper |
| Memory error, per qubit per step | 0.0005: leak 0.0004, phase flip (Z) 0.0001 | Helios paper, linear term and its leakage; putting the rest into Z is our assumption |

The Helios component rates are from Ransford et al., [arXiv:2511.05465](https://arxiv.org/abs/2511.05465).

**Assumptions that are ours, not the paper's.**

- A gate fault is either an *emission* (the gate is removed and the ion leaks or gets a Pauli error) or a Pauli error after the gate. Emissions are a share 0.597 of 1-qubit and 0.486 of 2-qubit faults, and half of them leak, which gives the leak chances above.
- No seepage: a leaked qubit stays leaked until it is reset.
- One memory step is one 2-qubit gate: the memory error is applied after each 2-qubit gate to each of its two qubits.
- Left out: preparation error, crosstalk, coherent phase error, ion loss, routing and the transport schedule.

**Where the model is simpler than its source.**

- The paper defines memory error per qubit per layer of ion transport, not per gate, and reports leakage of 4.0e-4 per layer as nearly all of a 5e-4 linear term. It also reports a quadratic term from slow noise, which the model omits.
- The paper's 2-qubit leak rate comes from a benchmark whose circuits also had memory error, and the paper names memory leakage as one source of it. The model adds memory leakage separately, so some leakage may be counted twice.
- The paper's readout numbers are errors of preparation and measurement together. The model uses them as readout flips.
- The paper's 2-qubit gate is the native ZZ rotation; the circuits here use CX with the same rate.
- The step from average infidelity to fault chance is approximate, and the memory rate is used directly as a chance.

### 2.2 What a leaked qubit does

The rules are those of [PECOS](https://github.com/PECOS-packages/PECOS). A gate that touches a leaked qubit is skipped whole, and **the partner qubit gets no extra error**. A leaked qubit reads 1. A reset brings it back. Models that damage the partner exist (Brown and Brown apply a random Pauli to it) and can be expected to give a different, likely larger, cost of leakage; we did not run them.

### 2.3 The five arms

| Arm | Gate emission and leaks | Memory error, per step | Extra reset |
| --- | --- | --- | --- |
| `full` | on | leak 0.0004, Z 0.0001 | no |
| `full_lru` | on | leak 0.0004, Z 0.0001 | yes |
| `gate_leak_only` | on | Z 0.0005 | no |
| `leak_as_depol` | every leak replaced by a random one of I, X, Y, Z (PECOS `leak2depolar`) | that replacement for 0.0004, Z 0.0001 | no |
| `pauli_only` | off (faults are Pauli only) | Z 0.0005 | no |

Two arms change more than leakage. In `gate_leak_only` and `pauli_only` the memory leakage is **replaced by dephasing**, not removed: the whole memory error becomes phase flips. So `full` against `pauli_only` is the **full model relative to the Pauli-only replacement**, not "the cost of leakage".

This matters for reading the two bases. A Z-basis memory experiment is upset by bit flips; an X-basis one by phase flips. The replacement arms put all memory error into phase flips, the kind the X basis feels and the Z basis mostly does not. That is part of why the X-basis ratios against `pauli_only` are near 1 at small distance and the Z-basis ratios are large. It is also why `leak_as_depol` has a *lower* X-basis error than `pauli_only` (d = 3: 0.000688 against 0.0012): its memory error contains fewer phase flips.

## 3. Method

**Circuits.** Stim's `rotated_memory_z` and `rotated_memory_x` with d rounds; `RX` is written as `R H` and `MX` as `H M`, so both simulators see the same gates. Ancillas are measured and reset every round. Data qubits are not, so in `full` a leaked data qubit stays leaked to the end.

**The reset gadget (`full_lru`).** Before every round after the first, each data qubit is moved onto a spare qubit: reset spare, CX data to spare, CX spare to data, reset old qubit. A leaked qubit is replaced by 0 (an error, but no longer leaked). It adds d x d spare qubits and, at d = 11, 2420 two-qubit gates to the 4840 of the plain circuit, each with the same noise.

**Decoder.** PyMatching on one graph per circuit, the same for all arms of that circuit. It is built from a Pauli approximation of the rates and **does not see leakage**. It does not match the noise exactly, in two ways, so part of any gap between arms may be decoder mismatch:

- its memory error is a phase flip at the full memory rate, which fits `pauli_only` and `gate_leak_only` but not `full`, `full_lru` or `leak_as_depol`, and it contains no emission or leakage;
- its gate errors are slightly weaker than the model's in every arm (it uses 0.75 x the 1-qubit and 15/16 x the 2-qubit fault chance).

**Sampling.** OtoQuant Ion samples measurement records in chunks of 1,000,000 shots, seed 1000 + chunk number. A cell (distance, basis, arm) stops at 200 or more logical errors, or at 50,000,000 shots. 771,000,000 shots in all.

**Statistics.** The logical error rate p_L is **per shot over d rounds**. Intervals are Wilson 95 % for p_L and 95 % log-normal for ratios. With fewer than 20 errors only an upper bound is given, and no ratio. A ratio is called *not resolved* when its interval contains 1.

**Rules fixed in advance.** Model, arms, sampling rule, reported comparisons and gates were written down and hashed before the main run (`study/PREREG.md` and two addenda). The hashes are our own; there is no outside time stamp. Timing runs of 100,000 shots per arm at d = 3, 5 and 11 (Z basis), with their error counts, had been seen before the rules were written.

## 4. Gates

All had to pass before the main run; the statistical ones at |z| < 3.5.

- **G1, noise off:** no detector and no observable fired, in every circuit.
- **G2, Pauli-only noise against Stim** with the same circuit and graph, 2,000,000 shots each. This test uses a readout flip of 0.0012 both ways, as the rules fixed in advance say, and not the smaller, unequal flips of the `pauli_only` arm. Its error rates are therefore higher than those in section 5 and must not be compared with them. The output of the first run was not kept; the table is a rerun of the same script with the release build.

| d | basis | ours | Stim | z |
| --- | --- | --- | --- | --- |
| 3 | Z | 791 | 725 | 1.70 |
| 3 | X | 2685 | 2755 | -0.95 |
| 5 | Z | 112 | 95 | 1.18 |
| 5 | X | 869 | 838 | 0.75 |

- **G3** (`full` and `full_lru`, d = 3 and 5) and **G4** (the other three arms, d = 3), against PECOS 0.11.0.dev0 on the same circuits and decoding path, 1,000,000 shots each. G4 was added by an addendum before the main run. The distance-5 PECOS cells were run in 40 pieces after a single call gave no output (second addendum). In all 14 cells |z| was at most 1.91, and the share of fired detectors differed by at most 0.00013.

| gate | d | basis | arm | ours | PECOS | z |
| --- | --- | --- | --- | --- | --- | --- |
| G3 | 3 | X | `full` | 1151 | 1123 | +0.59 |
| G3 | 3 | X | `full_lru` | 2517 | 2613 | -1.34 |
| G3 | 3 | Z | `full` | 835 | 825 | +0.25 |
| G3 | 3 | Z | `full_lru` | 1419 | 1396 | +0.43 |
| G3 | 5 | X | `full` | 411 | 389 | +0.78 |
| G3 | 5 | X | `full_lru` | 859 | 882 | -0.55 |
| G3 | 5 | Z | `full` | 257 | 292 | -1.49 |
| G3 | 5 | Z | `full_lru` | 343 | 395 | -1.91 |
| G4 | 3 | X | `gate_leak_only` | 1224 | 1209 | +0.30 |
| G4 | 3 | X | `leak_as_depol` | 692 | 676 | +0.43 |
| G4 | 3 | X | `pauli_only` | 1209 | 1177 | +0.66 |
| G4 | 3 | Z | `gate_leak_only` | 325 | 291 | +1.37 |
| G4 | 3 | Z | `leak_as_depol` | 554 | 493 | +1.89 |
| G4 | 3 | Z | `pauli_only` | 299 | 298 | +0.04 |

Agreement between simulators shows that the engine does what the model says. It does not show that the model describes a machine.

## 5. Results

This holds for every table and figure below: in this model **a skipped gate does not damage the partner, there is no seepage, and this is not a prediction for Helios**.

### 5.1 Logical error rate, Z basis

| d | `full` | `full_lru` | `gate_leak_only` | `leak_as_depol` | `pauli_only` |
| --- | --- | --- | --- | --- | --- |
| 3 | 0.000812 (0.000758 to 0.00087) | 0.00144 (0.00137 to 0.00152) | 0.000301 (0.000269 to 0.000337) | 0.000486 (0.000445 to 0.000531) | 0.000281 (0.00025 to 0.000316) |
| 5 | 0.000329 (0.000295 to 0.000367) | 0.000396 (0.000359 to 0.000437) | 4.58e-05 (4.02e-05 to 5.21e-05) | 9.87e-05 (8.8e-05 to 0.000111) | 3.7e-05 (3.24e-05 to 4.22e-05) |
| 7 | 0.000108 (9.5e-05 to 0.000124) | 7.73e-05 (6.8e-05 to 8.79e-05) | 4.88e-06 (4.26e-06 to 5.6e-06) | 1.35e-05 (1.18e-05 to 1.55e-05) | 4.18e-06 (3.65e-06 to 4.8e-06) |
| 9 | 4.64e-05 (4.08e-05 to 5.28e-05) | 1.47e-05 (1.28e-05 to 1.69e-05) | 7.2e-07 (5.2e-07 to 9.97e-07) | 1.54e-06 (1.23e-06 to 1.92e-06) | 4.2e-07 (2.75e-07 to 6.42e-07) |
| 11 | 2.88e-05 (2.53e-05 to 3.27e-05) | 2.46e-06 (2.06e-06 to 2.93e-06) | < 4.45e-07 | < 3.42e-07 | < 1.13e-07 |

At d = 11 three arms saw fewer than 20 errors (13, 9 and 1), so only upper bounds are given.

### 5.2 Logical error rate, X basis

| d | `full` | `full_lru` | `gate_leak_only` | `leak_as_depol` | `pauli_only` |
| --- | --- | --- | --- | --- | --- |
| 3 | 0.00116 (0.0011 to 0.00123) | 0.00258 (0.00248 to 0.00268) | 0.00121 (0.00114 to 0.00128) | 0.000688 (0.000638 to 0.000741) | 0.0012 (0.00114 to 0.00127) |
| 5 | 0.000393 (0.000356 to 0.000434) | 0.000834 (0.000779 to 0.000893) | 0.000405 (0.000367 to 0.000446) | 0.00015 (0.000134 to 0.000168) | 0.00038 (0.000344 to 0.00042) |
| 7 | 0.000159 (0.000142 to 0.000177) | 0.000236 (0.000208 to 0.000268) | 9.9e-05 (8.84e-05 to 0.000111) | 3e-05 (2.62e-05 to 3.43e-05) | 9.47e-05 (8.43e-05 to 0.000106) |
| 9 | 6.7e-05 (5.84e-05 to 7.69e-05) | 5.62e-05 (4.94e-05 to 6.41e-05) | 2.29e-05 (2e-05 to 2.62e-05) | 3.54e-06 (3.06e-06 to 4.1e-06) | 1.76e-05 (1.54e-05 to 2.01e-05) |
| 11 | 3.63e-05 (3.18e-05 to 4.15e-05) | 1.54e-05 (1.34e-05 to 1.76e-05) | 5.59e-06 (4.88e-06 to 6.41e-06) | 5.4e-07 (3.71e-07 to 7.86e-07) | 3.24e-06 (2.78e-06 to 3.78e-06) |

### 5.3 Full model relative to the Pauli-only replacement

![Ratios against distance: full over pauli_only, and full over full_lru](figures/ratios.png)

*Left: `full` / `pauli_only`. Right: `full` / `full_lru`; above 1 the reset helps. 95 % intervals. A skipped gate does not damage the partner, no seepage, not a prediction for Helios.*

p_L(`full`) / p_L(`pauli_only`):

| d | Z basis | X basis |
| --- | --- | --- |
| 3 | 2.89 (2.52 to 3.31) | 0.968 (0.893 to 1.05) |
| 5 | 8.89 (7.5 to 10.5) | 1.03 (0.898 to 1.19) |
| 7 | 25.9 (21.4 to 31.4) | 1.68 (1.43 to 1.97) |
| 9 | 110 (70.7 to 173) | 3.81 (3.14 to 4.62) |
| 11 | no ratio | 11.2 (9.15 to 13.7) |

- Z basis: the ratio is above 1 at d = 3 to 9 and grows with distance. The d = 9 value, 110 (70.7 to 173), rests on 21 errors in `pauli_only`. There is no ratio at d = 11.
- X basis: **not resolved at d = 3 (0.893 to 1.05) or d = 5 (0.898 to 1.19)**. Above 1 from d = 7.

### 5.4 Full model relative to leaks turned into random Paulis

p_L(`full`) / p_L(`leak_as_depol`):

| d | Z basis | X basis |
| --- | --- | --- |
| 3 | 1.67 (1.49 to 1.87) | 1.69 (1.54 to 1.86) |
| 5 | 3.33 (2.85 to 3.9) | 2.62 (2.25 to 3.04) |
| 7 | 8.02 (6.62 to 9.71) | 5.3 (4.45 to 6.31) |
| 9 | 30.1 (23.3 to 39) | 18.9 (15.5 to 23.2) |
| 11 | no ratio | 67.3 (45.1 to 100) |

Above 1 in every cell that has a ratio: a leak, which stays and switches gates off, costs more here than a random Pauli error at the moment of the leak. `leak_as_depol` keeps the emissions (the gate is still removed).

### 5.5 Full model relative to memory leakage replaced by dephasing

p_L(`full`) / p_L(`gate_leak_only`):

| d | Z basis | X basis |
| --- | --- | --- |
| 3 | 2.7 (2.36 to 3.08) | 0.961 (0.887 to 1.04) |
| 5 | 7.18 (6.07 to 8.5) | 0.97 (0.845 to 1.11) |
| 7 | 22.2 (18.4 to 26.9) | 1.61 (1.37 to 1.88) |
| 9 | 64.4 (45.4 to 91.6) | 2.93 (2.41 to 3.56) |
| 11 | no ratio | 6.49 (5.37 to 7.85) |

This changes only the memory term. Z basis: above 1 at d = 3 to 9. X basis: not resolved at d = 3 and 5, above 1 from d = 7.

### 5.6 The swap-style reset

p_L(`full`) / p_L(`full_lru`). Above 1 the reset lowers the error; below 1 it raises it.

| d | Z basis | X basis |
| --- | --- | --- |
| 3 | 0.562 (0.516 to 0.613) | 0.452 (0.422 to 0.484) |
| 5 | 0.831 (0.718 to 0.962) | 0.471 (0.418 to 0.531) |
| 7 | 1.4 (1.17 to 1.69) | 0.674 (0.569 to 0.797) |
| 9 | 3.15 (2.61 to 3.8) | 1.19 (0.985 to 1.44) |
| 11 | 11.7 (9.39 to 14.5) | 2.37 (1.96 to 2.86) |

- Z basis: the reset **hurts at d = 3 and 5** and helps from d = 7 (11.7 times at d = 11).
- X basis: the reset **hurts at d = 3, 5 and 7**, is not resolved at d = 9 (0.985 to 1.44), and helps at d = 11 (2.37).
- It is one gadget, with extra qubits and two extra noisy CX per data qubit per round. These results say nothing about leakage reduction in general.

### 5.7 Suppression factor

p_L(d) / p_L(d + 2): how much each step in distance helps.

| arm | basis | 3 to 5 | 5 to 7 | 7 to 9 | 9 to 11 |
| --- | --- | --- | --- | --- | --- |
| `full` | Z | 2.47 (2.17 to 2.81) | 3.03 (2.55 to 3.6) | 2.34 (1.94 to 2.81) | 1.61 (1.34 to 1.94) |
| `full` | X | 2.96 (2.64 to 3.32) | 2.47 (2.13 to 2.87) | 2.37 (1.99 to 2.83) | 1.84 (1.52 to 2.23) |
| `full_lru` | Z | 3.65 (3.26 to 4.08) | 5.12 (4.35 to 6.02) | 5.26 (4.36 to 6.34) | 5.98 (4.78 to 7.48) |
| `full_lru` | X | 3.09 (2.86 to 3.34) | 3.53 (3.06 to 4.08) | 4.2 (3.5 to 5.04) | 3.66 (3.04 to 4.42) |
| `gate_leak_only` | Z | 6.57 (5.53 to 7.8) | 9.38 (7.77 to 11.3) | 6.78 (4.76 to 9.66) | no ratio |
| `gate_leak_only` | X | 2.99 (2.67 to 3.35) | 4.09 (3.52 to 4.75) | 4.33 (3.62 to 5.17) | 4.09 (3.37 to 4.96) |
| `leak_as_depol` | Z | 4.93 (4.26 to 5.69) | 7.29 (6.1 to 8.72) | 8.79 (6.76 to 11.4) | no ratio |
| `leak_as_depol` | X | 4.59 (4.01 to 5.25) | 5 (4.19 to 5.96) | 8.47 (6.94 to 10.4) | 6.56 (4.37 to 9.83) |
| `pauli_only` | Z | 7.59 (6.37 to 9.06) | 8.84 (7.31 to 10.7) | 9.96 (6.36 to 15.6) | no ratio |
| `pauli_only` | X | 3.17 (2.82 to 3.55) | 4.01 (3.44 to 4.68) | 5.38 (4.51 to 6.43) | 5.43 (4.42 to 6.66) |

Without the reset, `full` has its smallest factor at the last step (1.61 in Z, 1.84 in X). With the reset the Z-basis factor rises from 3.65 to 5.98; the X-basis factor shows no steady rise (3.09, 3.53, 4.2, 3.66). Because each cell runs d rounds, and leaked data qubits pile up over rounds when nothing resets them, this factor **mixes the effect of distance with the effect of duration**.

### 5.8 Raw counts

Errors / shots for every cell.

| d | basis | `full` | `full_lru` | `gate_leak_only` | `leak_as_depol` | `pauli_only` |
| --- | --- | --- | --- | --- | --- | --- |
| 3 | Z | 812 / 1e+06 | 1444 / 1e+06 | 301 / 1e+06 | 486 / 1e+06 | 281 / 1e+06 |
| 3 | X | 1164 / 1e+06 | 2576 / 1e+06 | 1211 / 1e+06 | 688 / 1e+06 | 1203 / 1e+06 |
| 5 | Z | 329 / 1e+06 | 396 / 1e+06 | 229 / 5e+06 | 296 / 3e+06 | 222 / 6e+06 |
| 5 | X | 393 / 1e+06 | 834 / 1e+06 | 405 / 1e+06 | 300 / 2e+06 | 380 / 1e+06 |
| 7 | Z | 217 / 2e+06 | 232 / 3e+06 | 205 / 4.2e+07 | 203 / 1.5e+07 | 205 / 4.9e+07 |
| 7 | X | 318 / 2e+06 | 236 / 1e+06 | 297 / 3e+06 | 210 / 7e+06 | 284 / 3e+06 |
| 9 | Z | 232 / 5e+06 | 206 / 1.4e+07 | 36 / 5e+07 | 77 / 5e+07 | 21 / 5e+07 |
| 9 | X | 201 / 3e+06 | 225 / 4e+06 | 206 / 9e+06 | 177 / 5e+07 | 211 / 1.2e+07 |
| 11 | Z | 230 / 8e+06 | 123 / 5e+07 | 13 / 5e+07 | 9 / 5e+07 | 1 / 5e+07 |
| 11 | X | 218 / 6e+06 | 215 / 1.4e+07 | 207 / 3.7e+07 | 27 / 5e+07 | 162 / 5e+07 |

## 6. Limits

- One noise model, one code family, one decoder, one reset gadget. It is inspired by one machine's component rates and is not a model of that machine.
- A skipped gate does not damage the partner; no seepage; half of emissions leak by assumption; memory step by assumption.
- The decoder does not see leakage and its graph does not match the noise exactly (section 3). A decoder that knows about leakage, or uses detected leaks, could change every ratio.
- The logical error rates were cross-checked against PECOS only at d = 3 and 5 (`full`, `full_lru`) and d = 3 (the other arms). Those at d = 7, 9 and 11, where the largest ratios are, come from our engine alone.
- p_L is per shot over d rounds. It is not a rate per round.
- Cells stop on an error count, so the intervals are approximate. The arms of one distance and basis use the same seeds, and the ratio intervals assume independent samples. There is no correction for looking at many comparisons.
- Simulation only. Nothing was compared with a real device.

## 7. Prior work

Circuits that remove leakage by moving or resetting qubits are not ours either. The reset gadget here is a simple one of this kind:

- P. Aliferis and B. M. Terhal, "Fault-tolerant quantum computation for local leakage faults", Quantum Inf. Comput. 7, 139 (2007), [arXiv:quant-ph/0511065](https://arxiv.org/abs/quant-ph/0511065). Leakage-reduction units.
- A. G. Fowler, "Coping with qubit leakage in topological codes", Phys. Rev. A 88, 042308 (2013), [arXiv:1308.6642](https://arxiv.org/abs/1308.6642).
- M. Suchara, A. W. Cross and J. M. Gambetta, "Leakage suppression in the toric code", Quantum Inf. Comput. 15, 997 (2015), [arXiv:1410.8562](https://arxiv.org/abs/1410.8562). Compares several leakage-reduction circuits.

Leakage with trapped ions:

- N. C. Brown and K. R. Brown, "Comparing Zeeman qubits to hyperfine qubits in the context of the surface code", Phys. Rev. A 97, 052301 (2018), [arXiv:1803.02545](https://arxiv.org/abs/1803.02545). Surface-code simulations with leakage for two ytterbium ion qubits.
- N. C. Brown, M. Newman and K. R. Brown, "Handling leakage with subsystem codes", New J. Phys. 21, 073055 (2019), [arXiv:1903.03937](https://arxiv.org/abs/1903.03937).
- N. C. Brown and K. R. Brown, "Leakage mitigation for quantum error correction using a mixed qubit scheme", Phys. Rev. A 100, 032325 (2019), [arXiv:1904.10724](https://arxiv.org/abs/1904.10724).

Tools: [Stim](https://github.com/quantumlib/Stim) (C. Gidney, arXiv:2103.02202), [PyMatching](https://github.com/oscarhiggott/PyMatching) (O. Higgott and C. Gidney), PECOS (the PECOS developers). The ideas behind the sampler are credited in [NOTE.md](NOTE.md) and the NOTICE file.

## 8. How to reproduce

Everything is in the `study/` folder; `study/README.md` lists the files. The first check needs only Python: it verifies the recorded hashes, regenerates the result file from the raw counts and recomputes gates G3 and G4.

```
python study/check.py
```

To sample again: install the package with `stim==1.16.0` and `pymatching==2.4.0` and run `python study/rerun.py`, which repeats chunk 0 of all ten d = 3 cells and must give identical counts. On 29 December 2026 it did, for all ten. The full run is `study/run.py`. The versions of Python, Stim, PyMatching and NumPy used for the main run were not recorded.

The tables and numbers in this report are written by `scripts/leakage_report.py` and the figures by `scripts/leakage_charts.py`, both from the raw counts.
