# Fast sampling of Clifford circuits with gate removal and leakage

Yash Desale, OtoQuant Labs

Technical note, 26 December 2026. DOI: [10.5281/zenodo.25762083](https://doi.org/10.5281/zenodo.25762083).

## Summary
Trapped-ion noise models contain events that are not Pauli errors: a gate is removed when an ion emits, a qubit leaks and later returns. A simulator can handle such shots with one stabilizer tableau per shot, which is exact and slow. OtoQuant Ion keeps almost all of these shots in a bit-packed frame, and uses an even cheaper form for shots that only have Pauli errors. On nine circuits it had a higher rate than each of five current tools in every row we ran. The closest were qliff on Pauli noise (we reach 1.2 to 2 times its rate) and Ellis on leakage (1.3 to 2.5 times).

The central ideas are not ours (see Credit). Our contribution is one engine that combines them for a full ion-trap noise model, the way it decides which method each shot needs, an implementation tuned for speed, and the checks.

## Method

1. **Which errors happen does not depend on the quantum state.** So the error list of a shot is drawn first, and the shot is then sent to the cheapest method that is exact for it.
2. **Pauli errors only.** In the noiseless circuit every readout is either a fair coin or a fixed parity of earlier readouts. A backward sweep finds, for every possible Pauli error, which parities it breaks. A shot is then a few list look-ups. This is the idea behind Stim's detector error models, used here to produce full records. For up to 512 readouts whole rows are combined at once.
3. **Removed gates and leaks.** These turn the circuit C into another circuit C_s. A frame that skips the same operations is exact if and only if the shared reference record is possible for C_s (Ellis, Theorem 5). We test this in three steps, cheapest first: a certificate that holds for every pattern of removed gates in CSS-like circuits; a small linear-algebra test for the pattern of the shot, which also repairs the reference when it fails; and otherwise a new reference run for the pattern (as in QuasiStim).
4. **Collapse-type measurement crosstalk** still uses a tableau per shot.

## Accuracy

- **Against PECOS dev 5491e42d.** In 28 combinations of circuit and noise model, 400,000 shots of each simulator agreed (smallest p-value 0.031, limit 0.001). In 144 further tests one part of our noise model was removed or swapped on purpose, and every one was caught.
- **Replay.** 1,756,912 shots with removed gates or leaks were rebuilt one by one in a tableau. 12,818,728 outcomes were fixed by the circuit; none disagreed. Deliberately damaged inputs were caught in 295 of 374 cases (a damaged input does not always change a fixed outcome).
- **Before the race** the records of both tools were compared for each row (single readouts, pairs, mean weight). All rows passed, and a control with the wrong noise was caught. For the slowest tools only 150 to 2,000 shots were possible on the distance-11 codes, so there these comparisons find wiring errors, not small rate errors.
- **One high value, stated for completeness.** In a comparison of two of our own methods on the distance-11 CX code with full noise, the largest of 7,205 z-scores was 5.09. Seven of the nine large values belong to one stabilizer, and both runs had used the same method for this code, so it is a property of that pair of samples. Fresh seeds gave normal values.
- All of this is agreement between simulators. Nothing here was compared with a real device.

## Speed
**Rules.** The rule, the circuits, the versions and all scripts were fixed and hashed on our side before the race. The rules are in `bench/rules/` and the circuits in `bench/circuits/`, both unchanged and with their hashes; the scripts were rewritten for reading after the race (see `bench/README.md`). There is no outside time stamp. We had seen development timings on another machine before, and used them to improve the engine, so this is a confirmation and not a blind test. Each row: 5 pairs of runs in alternating order, a new process per run, at least 5 s of sampling. *Faster* means that every run of ours beat every run of the other tool. Set-up time is not included. No row was repeated. `python bench/check.py` recomputes every ratio, verdict and table line below from the raw rates in `results/`; it times nothing.

**Machines.** Intel i5-1334U with Windows for all rows except Ellis, which has no Windows build and ran on an Intel i7-12650H in WSL2. The source build of Stim was a separate later test on the second machine. Ratios from the two machines must not be combined.

**Noise.** *Pauli*: depolarizing after every gate (1e-4, 1e-3) and readout flips (1e-3). *Leakage*: the same, and each qubit of a 2-qubit gate leaks with chance 4e-4. *Full*: emission, Pauli faults and unequal readout flips.

| Against | Noise | Threads | Rows | Smallest ratio | Largest ratio |
|---|---|---|---|---|---|
| qliff 1.0.0, packed records | pauli | 1 | 9 | 1.21 (surf11cx) | 1.97 (surf5szz) |
| Ellis 0.2.0 (its frame method) | leak | 1 | 5 | 1.28 (surf7cx) | 2.49 (surf3cx) |
| qliff 1.0.0, one byte per bit | pauli | 1 | 9 | 1.53 (surf11cx) | 2.20 (surf5szz) |
| Clifft 0.15.0 | pauli | 1 | 9 | 2.11 (surf3cx) | 5.95 (MEM_RB56_L32) |
| Ellis 0.2.0 | pauli | 1 | 9 | 2.21 (surf11cx) | 4.37 (MEM_RB56_L32) |
| Clifft 0.15.0 | pauli | 12 | 4 | 2.25 (surf11cx) | 4.53 (MEM_RB56_L32) |
| qliff 1.0.0, packed records | leak | 1 | 4 | 3.91 (surf3cx) | 16.55 (surf11cx) |
| qliff 1.0.0, one byte per bit | leak | 1 | 4 | 3.93 (surf3cx) | 15.56 (surf11cx) |
| Stim 1.16.0, official wheel | pauli | 1 | 9 | 5.76 (MEM_RB56_L32) | 12.38 (surf5cx) |
| PECOS dev 5491e42d | full | 1 | 9 | 2,827 (surf11szz) | 6,663 (surf7szz) |


**Newer races.** On 30 and 31 December 2026 we raced the release again, with every tool at the fastest batch size we found for it. Several leads are smaller there. The table is in the README, section "Newer races"; where it differs from this one, use the newer one.

**Withdrawn on 31 December 2026: Clifft on leakage.** The first version of this note gave ratios of 7.36 to 431,487 (one thread, 9 rows) and 21,485 (12 threads, 1 row). Clifft ran there with `execution="auto"`. It also offers `execution="online"`, which we had not tried and which is far faster on most of these circuits, so those rows were unfair to Clifft. Raced again under a new rule, each at the fastest set-up we found, the ratios are 5.19 (MEM_RB56_L32) to 1,128 (surf11cx). The 12-thread row was not repeated. The old raw rates stay in `results/` for the record.

**Reading the large numbers.** Ellis itself chooses to hand native-ZZ circuits with leakage to Clifft. These rows measure Ellis as it comes, not Clifft at its best, and compare a special method with a general one:

| Against | Noise | Threads | Rows | Smallest ratio | Largest ratio |
|---|---|---|---|---|---|
| Ellis 0.2.0 (handed to Clifft) | leak | 1 | 4 | 23.23 (surf11szz) | 553 (surf3szz) |

They say nothing about either tool on the problems they are built for. The same holds for the PECOS row above: PECOS runs every shot, gate by gate, through a stabilizer simulator, which is general but slow.

**Size unstable.** In 8 of the 85 rows the runs of one tool varied by more than 20 %. The direction is safe, the size is not a firm number: Clifft surf11szz leak (withdrawn), Clifft surf7cx pauli 12 threads, Ellis surf5szz pauli, Ellis surf5szz leak, Ellis surf7szz pauli, Ellis surf11szz leak, Ellis MEM_RB56_L32 pauli, Ellis MEM_RB56_L32 leak.

**Stim.** The race used the official wheel, which has SSE2 code at most, while our engine uses AVX2. We therefore also built Stim 1.16.0 from source for the processor. Its rate was up to 2.2 times that of the wheel, and ours was 4.8 to 11.2 times its rate (9 of 9 rows; sizes unstable on surf7cx, surf11cx, surf11szz and MEM_RB56_L32). The sampler used is Stim's measurement sampler (`compile_sampler`), not its detector sampler, which gives a different output.

**Other conditions that matter**

- Our engine was compiled with Rust 1.96.0 on Windows and 1.97.0 on Linux. The compiler matters: with Rust 1.100.0 the surf5cx Pauli row ran about 15 % slower. The release build gives the same records as the raced build at the same seeds, and on surf5cx almost the same speed when built with Rust 1.96.0 (ratio 0.987 +- 0.004, 30 pairs). On the two closest cases, timed again on the i5-1334U, the release code ran at 0.986 (surf11cx, Pauli) and 0.997 (surf7cx, leakage) times the rate of the raced build (medians of 10 pairs; single pairs ranged from 0.97 to 1.01).
- The other tools on Windows are official wheels, except PECOS, which we built from source in release mode; the fastest of four PECOS set-ups was used, with one worker, and converting its result object was not timed.
- qliff has no native ZZ or sqrt(Y) gate and ran an equivalent sequence, with noise added once.
- Our sampler reuses the memory of a released result; the other tools take new memory.
- Not raced: leakage against PECOS, qliff on native-ZZ leakage, Stim on leakage, emission noise against any tool but PECOS, GPUs, and any circuit outside this list.
- The race had 11 circuits and 104 rows. Two circuits come from a repository without a licence, so we do not redistribute them and leave out their 19 rows here. All 19 also read *faster*.

## Limits
Clifford circuits only; no coherent errors; no classical control; circuits with collapse-type crosstalk are much slower than the figures above.

An application of the engine to leakage in surface codes is reported separately in [LEAKAGE-STUDY.md](LEAKAGE-STUDY.md).

## Credit
Stim (arXiv:2103.02202), Ellis (arXiv:2611.26173), QuasiStim (arXiv:2610.15975), PECOS (github.com/PECOS-packages/PECOS), Clifft and qliff. See NOTICE.
