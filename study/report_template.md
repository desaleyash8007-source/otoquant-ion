# Leakage in a trapped-ion surface code: a simulation study

Yash Desale, OtoQuant Labs

{{status}} Part of OtoQuant Ion 0.1.0, which is source available under its own licence. {{cite}}

## In short

**The problem.** A quantum computer protects information by spreading it over many physical qubits, in an *error-correcting code*. A larger code (larger *distance*, d) should fail less often. An ion used as a qubit can do something a textbook error cannot: it can **leak**, that is, drop into an internal state that is neither 0 nor 1. A leaked qubit stays broken until it is reset, and the gates that touch it do nothing.

**What we did.** We simulated the surface code, a standard error-correcting code, under a noise model built from published component error rates of the Quantinuum Helios machine plus stated assumptions. We ran it five ways, switching leakage terms on and off, at d = 3, 5, 7, 9 and 11, and counted how often the protected information was lost (the *logical error rate*). The software that reads the error signals (the *decoder*) was not told which qubits had leaked.

**What we found, inside this model.**

- The test is run twice, protecting a 0-or-1 value (*Z basis*) and a plus-or-minus value (*X basis*). In the comparison model, *Pauli-only*, there are no emissions or leaks, and all memory error is turned into one ordinary kind of error (a phase flip, which mostly disturbs the X basis).
- In the Z basis the full model fails more often than the Pauli-only one: {{r_z3_pauli_only}} times as often at d = 3 (95 % interval {{ri_z3_pauli_only}}) and {{r_z9_pauli_only}} times at d = 9 ({{ri_z9_pauli_only}}; the smaller side rests on {{k_z9_pauli_only}} errors).
- In the X basis the same comparison shows **no resolved difference at d = 3 and d = 5**, and {{r_x11_pauli_only}} times ({{ri_x11_pauli_only}}) at d = 11.
- That comparison also changes the kind of memory error. A closer one keeps everything and turns only each leak into a random ordinary error. Against it the full model fails more often in every case with enough errors to compare: at d = 3, {{r_z3_leak_as_depol}} times ({{ri_z3_leak_as_depol}}) in the Z basis and {{r_x3_leak_as_depol}} times ({{ri_x3_leak_as_depol}}) in the X basis; {{r_z9_leak_as_depol}} times ({{ri_z9_leak_as_depol}}) at d = 9 in Z, and {{r_x11_leak_as_depol}} times ({{ri_x11_leak_as_depol}}, on {{k_x11_leak_as_depol}} errors) at d = 11 in X.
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
| 1-qubit gate: average infidelity | {{inf1}} | Helios paper |
| 1-qubit gate: total fault chance (1.5 x infidelity) | {{p1}} | conversion |
| 1-qubit gate: leak chance | {{leak1}} | Helios paper |
| 2-qubit gate: average infidelity | {{inf2}} | Helios paper |
| 2-qubit gate: total fault chance (1.25 x infidelity) | {{p2}} | conversion |
| 2-qubit gate: leak chance (the pair together) | {{leak2}} | Helios paper |
| Readout flip, 0 read as 1 / 1 read as 0 | {{pm0}} / {{pm1}} | Helios paper |
| Memory error, per qubit per step | {{pmem}}: leak {{pmem_l}}, phase flip (Z) {{pmem_z}} | Helios paper, linear term and its leakage; putting the rest into Z is our assumption |

The Helios component rates are from Ransford et al., [arXiv:2511.05465](https://arxiv.org/abs/2511.05465).

**Assumptions that are ours, not the paper's.**

- A gate fault is either an *emission* (the gate is removed and the ion leaks or gets a Pauli error) or a Pauli error after the gate. Emissions are a share {{em1}} of 1-qubit and {{em2}} of 2-qubit faults, and half of them leak, which gives the leak chances above.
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
| `full` | on | leak {{pmem_l}}, Z {{pmem_z}} | no |
| `full_lru` | on | leak {{pmem_l}}, Z {{pmem_z}} | yes |
| `gate_leak_only` | on | Z {{pmem}} | no |
| `leak_as_depol` | every leak replaced by a random one of I, X, Y, Z (PECOS `leak2depolar`) | that replacement for {{pmem_l}}, Z {{pmem_z}} | no |
| `pauli_only` | off (faults are Pauli only) | Z {{pmem}} | no |

Two arms change more than leakage. In `gate_leak_only` and `pauli_only` the memory leakage is **replaced by dephasing**, not removed: the whole memory error becomes phase flips. So `full` against `pauli_only` is the **full model relative to the Pauli-only replacement**, not "the cost of leakage".

This matters for reading the two bases. A Z-basis memory experiment is upset by bit flips; an X-basis one by phase flips. The replacement arms put all memory error into phase flips, the kind the X basis feels and the Z basis mostly does not. That is part of why the X-basis ratios against `pauli_only` are near 1 at small distance and the Z-basis ratios are large. It is also why `leak_as_depol` has a *lower* X-basis error than `pauli_only` (d = 3: {{p_x3_leak_as_depol}} against {{p_x3_pauli_only}}): its memory error contains fewer phase flips.

## 3. Method

**Circuits.** Stim's `rotated_memory_z` and `rotated_memory_x` with d rounds; `RX` is written as `R H` and `MX` as `H M`, so both simulators see the same gates. Ancillas are measured and reset every round. Data qubits are not, so in `full` a leaked data qubit stays leaked to the end.

**The reset gadget (`full_lru`).** Before every round after the first, each data qubit is moved onto a spare qubit: reset spare, CX data to spare, CX spare to data, reset old qubit. A leaked qubit is replaced by 0 (an error, but no longer leaked). It adds d x d spare qubits and, at d = 11, {{cx11_extra}} two-qubit gates to the {{cx11}} of the plain circuit, each with the same noise.

**Decoder.** PyMatching on one graph per circuit, the same for all arms of that circuit. It is built from a Pauli approximation of the rates and **does not see leakage**. It does not match the noise exactly, in two ways, so part of any gap between arms may be decoder mismatch:

- its memory error is a phase flip at the full memory rate, which fits `pauli_only` and `gate_leak_only` but not `full`, `full_lru` or `leak_as_depol`, and it contains no emission or leakage;
- its gate errors are slightly weaker than the model's in every arm (it uses 0.75 x the 1-qubit and 15/16 x the 2-qubit fault chance).

**Sampling.** OtoQuant Ion samples measurement records in chunks of 1,000,000 shots, seed 1000 + chunk number. A cell (distance, basis, arm) stops at 200 or more logical errors, or at 50,000,000 shots. {{total_shots}} shots in all.

**Statistics.** The logical error rate p_L is **per shot over d rounds**. Intervals are Wilson 95 % for p_L and 95 % log-normal for ratios. With fewer than 20 errors only an upper bound is given, and no ratio. A ratio is called *not resolved* when its interval contains 1.

**Rules fixed in advance.** Model, arms, sampling rule, reported comparisons and gates were written down and hashed before the main run (`study/PREREG.md` and two addenda). The hashes are our own; there is no outside time stamp. Timing runs of 100,000 shots per arm at d = 3, 5 and 11 (Z basis), with their error counts, had been seen before the rules were written.

## 4. Gates

All had to pass before the main run; the statistical ones at |z| < 3.5.

- **G1, noise off:** no detector and no observable fired, in every circuit.
- **G2, Pauli-only noise against Stim** with the same circuit and graph, 2,000,000 shots each. This test uses a readout flip of 0.0012 both ways, as the rules fixed in advance say, and not the smaller, unequal flips of the `pauli_only` arm. Its error rates are therefore higher than those in section 5 and must not be compared with them. The output of the first run was not kept; the table is a rerun of the same script with the release build.

{{table_g2}}

- **G3** (`full` and `full_lru`, d = 3 and 5) and **G4** (the other three arms, d = 3), against PECOS 0.11.0.dev0 on the same circuits and decoding path, 1,000,000 shots each. G4 was added by an addendum before the main run. The distance-5 PECOS cells were run in 40 pieces after a single call gave no output (second addendum). In all {{gate_cells}} cells |z| was at most {{gate_maxz}}, and the share of fired detectors differed by at most {{gate_fired}}.

{{table_gates}}

Agreement between simulators shows that the engine does what the model says. It does not show that the model describes a machine.

## 5. Results

This holds for every table and figure below: in this model **a skipped gate does not damage the partner, there is no seepage, and this is not a prediction for Helios**.

### 5.1 Logical error rate, Z basis

{{table_p_z}}

At d = 11 three arms saw fewer than 20 errors ({{k_z11_gate_leak_only}}, {{k_z11_leak_as_depol}} and {{k_z11_pauli_only}}), so only upper bounds are given.

### 5.2 Logical error rate, X basis

{{table_p_x}}

### 5.3 Full model relative to the Pauli-only replacement

![Ratios against distance: full over pauli_only, and full over full_lru](figures/ratios.png)

*Left: `full` / `pauli_only`. Right: `full` / `full_lru`; above 1 the reset helps. 95 % intervals. A skipped gate does not damage the partner, no seepage, not a prediction for Helios.*

p_L(`full`) / p_L(`pauli_only`):

{{table_r_pauli_only}}

- Z basis: the ratio is above 1 at d = 3 to 9 and grows with distance. The d = 9 value, {{r_z9_pauli_only}} ({{ri_z9_pauli_only}}), rests on {{k_z9_pauli_only}} errors in `pauli_only`. There is no ratio at d = 11.
- X basis: **not resolved at d = 3 ({{ri_x3_pauli_only}}) or d = 5 ({{ri_x5_pauli_only}})**. Above 1 from d = 7.

### 5.4 Full model relative to leaks turned into random Paulis

p_L(`full`) / p_L(`leak_as_depol`):

{{table_r_leak_as_depol}}

Above 1 in every cell that has a ratio: a leak, which stays and switches gates off, costs more here than a random Pauli error at the moment of the leak. `leak_as_depol` keeps the emissions (the gate is still removed).

### 5.5 Full model relative to memory leakage replaced by dephasing

p_L(`full`) / p_L(`gate_leak_only`):

{{table_r_gate_leak_only}}

This changes only the memory term. Z basis: above 1 at d = 3 to 9. X basis: not resolved at d = 3 and 5, above 1 from d = 7.

### 5.6 The swap-style reset

p_L(`full`) / p_L(`full_lru`). Above 1 the reset lowers the error; below 1 it raises it.

{{table_r_full_lru}}

- Z basis: the reset **hurts at d = 3 and 5** and helps from d = 7 ({{r_z11_full_lru}} times at d = 11).
- X basis: the reset **hurts at d = 3, 5 and 7**, is not resolved at d = 9 ({{ri_x9_full_lru}}), and helps at d = 11 ({{r_x11_full_lru}}).
- It is one gadget, with extra qubits and two extra noisy CX per data qubit per round. These results say nothing about leakage reduction in general.

### 5.7 Suppression factor

p_L(d) / p_L(d + 2): how much each step in distance helps.

{{table_sup}}

Without the reset, `full` has its smallest factor at the last step ({{s_z9_full}} in Z, {{s_x9_full}} in X). With the reset the Z-basis factor rises from {{s_z3_full_lru}} to {{s_z9_full_lru}}; the X-basis factor shows no steady rise ({{s_x3_full_lru}}, {{s_x5_full_lru}}, {{s_x7_full_lru}}, {{s_x9_full_lru}}). Because each cell runs d rounds, and leaked data qubits pile up over rounds when nothing resets them, this factor **mixes the effect of distance with the effect of duration**.

### 5.8 Raw counts

Errors / shots for every cell.

{{table_counts}}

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
