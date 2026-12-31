# Race rule, Clifft on leakage, 31 Dec 2026 (written before any run of this race)
Why: the published Clifft leakage rows (docs/NOTE.md of OtoQuant Ion 0.1.0: 7.36 to 431,487) used `clifft.noncomp.compile(..., execution="auto")`. Clifft 0.15.0 also offers `execution="online"`. We had not tried it. Those rows were therefore not fair to Clifft.
Question: is OtoQuant Ion 0.1.0, as published, faster than Clifft 0.15.0 at full measurement records with leakage, when both run at the fastest set-up we find?
- Ours: the Linux build of 0.1.0 raced on 30 Dec (kit2/pkgs). Clifft: its 0.15.0 wheel. Machine: HP i5-1334U, WSL2 "Ubuntu", one thread, pinned to virtual CPU 2.
- Rows: the 9 circuits, noise "leak" of tools.py. Large circuits first. All rows reported, whatever they say.
- select: ours in one call or 1024, 4096, 16384, 65536 shots a call; Clifft "auto" in one call, 16384 or 65536 shots a call, and "online" in one call; two 1 s runs each, the slower counts.
- gate: 200,000 shots, all readouts, pairs at distance 1, 2, 8, 24, mean weight; 1e-4 with Bonferroni. Control: leakage against no leakage must be caught.
- race: 5 alternating pairs in fresh processes, 5 s of call time; ratio of the medians; FASTER only if our slowest run beats their fastest; "size unstable" above 20 % spread; VOID above 1.15 processors.
- Output: ours packed bits, Clifft one byte per bit (its only form here), as in the published rows.
- One race. The published table is corrected by these rows. The 12-thread Clifft leakage row (21,485) is withdrawn, not repeated.
Seen before this rule (one run each, about 4 s, different cores at once): Clifft online against auto: 4 to 374 times faster on the surface codes, slower on MEM_RB56_L32. Ion against the better of the two: about 3.9 (MEM_RB56_L32), 21 (surf11szz), 118 (surf7szz), 340 to 550 (surf3, surf5, surf7cx), 1,250 (surf11cx).
