# Leakage study: rules fixed before the main run (26 Dec 2026)

Kind of study: a demonstration. That leakage hurts ion-trap surface codes is known (Brown & Brown 2018; Brown, Newman &
Brown arXiv:1903.03937; Brown & Brown PRA 100, 032325). The question here: in a Quantinuum-style model with gate emission,
gate leakage and transport (memory) leakage, how much logical error does each term add at d = 3, 5, 7, 9, 11, with a
decoder that does not see leakage? "Not found published" rests on a short web search only.

Seen before this file was written: timing runs of 1e5 shots per arm at d = 3, 5, 11 (memory Z), including their error
counts. The noise values and arms in common.py were written before those runs and are not changed.

Code: OtoQuant Ion f1b47e4 (unchanged). Model, circuits, graph: common.py in this folder (hash in PREREG.sha256).
Noise: component rates from arXiv:2511.05465 (Helios): 1Q infidelity 2.5e-5 (leak 1.12e-5), 2Q 7.9e-4 (leak 2.4e-4),
readout 8e-4 / 1.6e-4, linear memory 5e-4 per transport step, mostly leakage (we use L 0.8, Z 0.2, applied after each 2Q
gate to its two qubits). ASSUMPTIONS, not from the paper: half of emissions leak; no seepage (a leaked qubit stays leaked
until reset); memory step = one 2Q gate. Left out: preparation error, crosstalk, coherent phase, ion loss, routing.
This is not a prediction for Helios, which does not run these circuits.

Leaked-qubit rule (PECOS semantics): a gate touching a leaked qubit is skipped whole; a leaked qubit reads 1.

Circuits: Stim rotated_memory_z and rotated_memory_x, rounds = d, with RX written as R H and MX as H M. full_lru adds, before every round after the first, a
reset-CX-CX-reset move of each data qubit to a spare qubit (with the same gate noise).
Arms: full, full_lru, gate_leak_only (no memory leakage), leak_as_depol (leaks replaced by depolarizing, PECOS
leak2depolar), pauli_only (no emission, no leakage).
Decoder: PyMatching on a graph from proxy_graph_circuit (same graph for all arms of one circuit). Leakage-blind.

Sampling: chunks of 1e6 shots (seed = 1000 + chunk number, per cell), a cell stops at >= 200 logical errors or 5e7 shots.
Report p_L per shot and per basis with Wilson 95% intervals. Cells with fewer than 20 errors: upper bound only.
Reported comparisons: full / pauli_only, full / leak_as_depol, full / gate_leak_only, full / full_lru, and the
suppression factor p_L(d) / p_L(d+2) per arm. No other comparison is headlined.

Gates, all must pass before the main run (|z| < 3.5 for the statistical ones):
G1 noise off: all detectors and observables are 0, every circuit.
G2 pauli_only with symmetric readout (1.2e-3 both ways): our sampler vs Stim's sampler on the matching Stim circuit,
   same graph, d = 3 and 5, both bases, 2e6 shots each.
G3 full and full_lru: our sampler vs PECOS 0.11.0.dev0, same QASM and decode path, d = 3 and 5, both bases, 1e6 shots.
A failed gate is recorded, fixed, and all gates rerun. Any change to this file after today is a dated addendum.
