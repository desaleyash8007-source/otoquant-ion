# Race rule, qliff on a second laptop, 31 Dec 2026 (written before any run of this race)
Question: in noisy trials on 30 Dec on this laptop in WSL2, qliff 1.0.0 was faster than OtoQuant Ion 0.1.0 on surf11cx and surf11szz (ion/qliff 0.70 to 0.87). Does that hold in a proper race?
- Machine: Intel i7-12650H laptop, mains power, high-performance plan. Windows 11 and WSL2 "Ubuntu", one after the other, reported apart. One thread. Windows: held on logical processors 0 to 3 (performance cores). WSL2: pinned to virtual CPU 2, which is not guaranteed to be a fixed core.
- Builds: the same files as raced on 30 Dec. Ours: Windows e640fff3, Linux 1fa23f5ca8ddf992. qliff 1.0.0 wheels, AVX2 core (Linux 6db940fc7346804c).
- Rows: the 9 circuits, Pauli noise, packed records. All rows reported, losses first.
- select, gate, race, verdict words, "size unstable", VOID: as in RULE-V2-2026-12-30.md (each tool at the fastest of five batch sizes; 200,000-shot gate; 5 alternating pairs, 5 s each). Control: our leakage records against qliff's records without leakage must be told apart.
- One race per system. It is not repeated because of its result. The desktop stays in light use; no copy or build of ours runs during it.
- Any row that reads SLOWER goes into the README and into the announcement.
