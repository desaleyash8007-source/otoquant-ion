# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""The rows of the race: (leg, our tool, rival tool, circuit, noise, threads, shots for the gate).

q is OtoQuant Ion with packed records, q_u8 with one byte per bit. Slow tools get fewer shots in the gate.
"""

CX = ["surf3cx", "surf5cx", "surf7cx", "surf11cx"]
ZZ = ["surf3szz", "surf5szz", "surf7szz", "surf11szz"]
CIRCUITS = CX + ZZ + ["MEM_RB56_L32"]

ELLIS_LEAK_SHOTS = {"surf11cx": 50_000, "surf11szz": 20_000, "surf7szz": 50_000}
CLIFFT_LEAK_SHOTS = {"surf7cx": 20_000, "surf7szz": 20_000, "surf11cx": 2_000, "surf11szz": 2_000}
PECOS_SHOTS = {
    "surf3cx": 20_000,
    "surf3szz": 20_000,
    "surf5cx": 5_000,
    "surf5szz": 5_000,
    "surf7cx": 2_000,
    "surf7szz": 1_000,
    "surf11cx": 300,
    "surf11szz": 150,
}


def rows(which):
    out = []
    if which == "ellis":
        for c in CIRCUITS:
            out.append(("F", "q", "ellis", c, "pauli", 1, 200_000))
            out.append(("G", "q", "ellis", c, "leak", 1, ELLIS_LEAK_SHOTS.get(c, 100_000)))
        return out
    for c in CIRCUITS:
        out.append(("A", "q", "clifft", c, "pauli", 1, 200_000))
        out.append(("A", "q", "stim", c, "pauli", 1, 200_000))
        out.append(("B", "q", "qliff", c, "pauli", 1, 200_000))
        out.append(("B8", "q_u8", "qliff_u8", c, "pauli", 1, 200_000))
        out.append(("C", "q_u8", "clifft", c, "leak", 1, CLIFFT_LEAK_SHOTS.get(c, 100_000)))
        out.append(("D", "q_u8", "pecos", c, "full", 1, PECOS_SHOTS.get(c, 10_000)))
    for c in CX:
        out.append(("H", "q", "qliff", c, "leak", 1, 100_000))
        out.append(("H8", "q_u8", "qliff_u8", c, "leak", 1, 100_000))
    # 12 threads: same models as legs A and C, whose gate they use
    for c in ("surf7cx", "surf7szz", "surf11cx", "MEM_RB56_L32"):
        out.append(("E", "q", "clifft", c, "pauli", 12, 0))
    out.append(("E", "q_u8", "clifft", "surf7szz", "leak", 12, 0))
    return out
