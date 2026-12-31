# Race rule, 25 Dec 2026 (written and hashed before any official timing; no HP speed of these tools was seen before it)

## Question
Is engine Q faster than every pinned rival on the same circuit, the same noise and the same kind of output, at equal accuracy?

## Pinned tools
| Tool | Version | Where |
|---|---|---|
| ours | commit 6ab1817; Windows wheel 1db097b5bd35343f; Linux wheel 20709bf64cc18af0 (same source) | both |
| PECOS | dev 5491e42d (0.11.0.dev0) | HP |
| Clifft | 0.15.0 | HP |
| qliff | 1.0.0 | HP |
| Stim | 1.16.0 | HP |
| Ellis | ac7754e = 0.2.0 (with clifft 0.13.0, stim 1.16.0) | WSL2 on the Acer: it has no Windows build |
HP = i5-1334U, Windows, mains power. Definition of everything that runs: worker.py, tools.py, rows.py, race.py, agree.py, host-*.json, circuits/. RULE.sha256 holds all hashes; they are verified on both machines before the first step.

## Rows (rows.py; 82 on the HP, 22 in WSL)
| Leg | Rival | Noise | Circuits | Threads | Output, both sides |
|---|---|---|---|---|---|
| A | Clifft, Stim | pauli | all 11 | 1 | packed bits |
| B, B8 | qliff | pauli | all 11 | 1 | B packed (its own form), B8 one byte per bit |
| C | Clifft | leak | all 11 | 1 | one byte per bit |
| H, H8 | qliff | leak | 4 CX surface codes, GHZ | 1 | as B, B8 |
| D | PECOS | full | all 11 | 1 | ours one byte per bit; PECOS its own result object, conversion NOT timed |
| E | Clifft | pauli x5, leak x1 | | 12 | as A, C |
| F, G | Ellis | pauli, leak | all 11 | 1 | packed bits |

Noise is raced only where both tools can express the same model. NOT raced, and said with any result: leak against PECOS; qliff on native-ZZ leak; Stim on leak; emission noise against anyone but PECOS.
qliff has no native ZZ or sqrt(Y): it runs an equivalent sequence of its own gates with noise only once. This costs it time and is said with its rows.
Clifft and Ellis choose their own route; the route is recorded per row. On leak rows Clifft uses its general trajectory route, and Ellis falls back to Clifft on native-ZZ and MB leak rows: those ratios compare a special against a general method.
Our Sampler keeps the memory of one released result (1 to 256 MiB) for the next call. The harness releases each result before the next call, as a batch user would; the other tools take fresh memory. One call is limited to 250 MB of output for every tool.

## Order
1. select (HP): PECOS, 4 set-ups per circuit (stabilizer / sparse_stab, built once / fresh), one 2 s run each; the fastest is raced. Wording: "fastest of these four set-ups".
2. gate: records of both tools on every row (leg E: covered by A / C). Statistic: max |z| over all readouts, pairs at distance 1, 2, 8, 24 and the mean weight. PASS if below the Bonferroni limit at 1e-4. The control (leak against no leak) must be CAUGHT, or the race does not start.
   A row that fails or errors is not raced and is reported. No second try without a dated addendum.
   Shots in the gate are few for the slowest rivals (PECOS surf11: 150 to 300; Clifft leak surf11: 2000). There the gate finds wiring errors, not small rate errors; accuracy rests on test A1, the exact replay test and the smaller circuits.
3. race: 5 pairs, order alternating, a fresh process for every run: set-up (reported, not in the rate), warm-up, probe, then calls of fixed size until 5 s of call time. HP one-thread runs are held on the performance cores at above-normal priority, both sides alike. Limit 1800 s a run.

## Verdict per row
- ratio = median(ours) / median(rival).
- FASTER: every run of ours beats every run of the rival. SLOWER: the reverse. ABOUT EQUAL: the runs overlap.
- "size unstable" is added if (max - min) / median > 0.20 on either side: then the direction may be claimed, the size may not be quoted as a firm number.
- "Faster than every tool in this race" may be said only if all 104 rows read FASTER. Every other row is named with any summary.

## Conduct
- One race. No repeats, no tuning of ours, no change of rows after a number is seen. A technical stop (power, network, drive) may be resumed from the first row without a result, noted with time.
- Nothing else heavy that I start runs on the machine being timed. The Acer also runs the owner's browser and other jobs: the WSL legs are noisier than the HP legs.
- WSL results are on another machine and OS; they are never put in one ratio with HP numbers.

## Seen before this rule (disclosure)
- Short development timings on the Acer (1 s a side, noisy) of every row type except PECOS and Stim-on-HP. They were used to improve our engine: qliff first beat it on plain noise, which led to the row form, the faster record writer and the memory reuse. Last values: against qliff pauli 1.17 to 5.3 except surf11szz packed, 0.66 to 1.99 in five tries; qliff leak 1.7 to 15; Clifft pauli above 2; Clifft leak 6.5 and up; Ellis 22 of 22, smallest 1.22 (surf7cx leak).
- The HP race of 18 Dec 2026 on older versions (PECOS 6d03a03, Clifft 0.14.0, ours 010c79c).
The race is therefore a confirmation on another machine, not a blind test.

## Accuracy
Test A1 against PECOS 5491e42d itself, fresh shots on the HP: 86/86 and 86/86 with engine ac67788, all wrong-model variants caught (results/a1_live.json). Repeated on the HP with the raced wheel: 86/86 and 86/86 (results/a1_live_final.json).
