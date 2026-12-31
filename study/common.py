import json, numpy as np, stim

def stim_circuit(d, rounds):
    return stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=rounds).flattened()

def to_qasm(c):
    idx, body, m = {}, [], 0
    q = lambda t: "q[%d]" % idx.setdefault(t.value, len(idx))
    for ins in c:
        n, t = ins.name, ins.targets_copy()
        if n in ("DETECTOR", "OBSERVABLE_INCLUDE", "QUBIT_COORDS", "SHIFT_COORDS", "TICK"):
            continue
        if n == "R": body += ["reset %s;" % q(x) for x in t]
        elif n == "H": body += ["h %s;" % q(x) for x in t]
        elif n == "CX": body += ["cx %s,%s;" % (q(a), q(b)) for a, b in zip(t[::2], t[1::2])]
        elif n in ("M", "MR"):
            for x in t:
                body.append("measure %s -> c[%d];" % (q(x), m)); m += 1
            if n == "MR": body += ["reset %s;" % q(x) for x in t]
        else:
            raise ValueError("unhandled " + n)
    assert m == c.num_measurements
    return "OPENQASM 2.0;\nqreg q[%d];\ncreg c[%d];\n%s\n" % (len(idx), m, "\n".join(body))

def proxy_dem_circuit(c, p1, p2, pm, pp):
    """Pauli-only approximation used to build the (leakage-blind) matching graph."""
    out = stim.Circuit()
    for ins in c:
        n, t = ins.name, ins.targets_copy()
        if n in ("M", "MR"): out.append("X_ERROR", t, pm)
        out.append(ins)
        if n == "R" or n == "MR": out.append("X_ERROR", t, pp)
        elif n == "H": out.append("DEPOLARIZE1", t, p1)
        elif n == "CX": out.append("DEPOLARIZE2", t, p2)
    return out

# ---- study model (Helios-inspired component rates, arXiv 2511.05465) ----
P1 = 1.5 * 2.5e-5          # total fault chance per 1Q gate (average infidelity 2.5e-5)
P2 = 1.25 * 7.9e-4         # total fault chance per 2Q gate (average infidelity 7.9e-4)
E1 = 1.12e-5 / (0.5 * P1)  # emission share so that leak chance per 1Q gate = 1.12e-5
E2 = 2.4e-4 / (0.5 * P2)   # emission share so that leak chance per 2Q gate = 2.4e-4
PM0, PM1, PMEM = 8e-4, 1.6e-4, 5e-4
EM1 = {"X": 1, "Y": 1, "Z": 1, "L": 3}                                  # half of emissions leak (assumption)
EM2 = {"IL": 3, "LI": 3, "IX": 1, "IY": 1, "IZ": 1, "XI": 1, "YI": 1, "ZI": 1}

FULL = dict(p1=P1, p2=P2, p1_emission_ratio=E1, p2_emission_ratio=E2, p1_emission_model=EM1, p2_emission_model=EM2,
            p_meas_0=PM0, p_meas_1=PM1, idle_after_2q_linear_p=PMEM, idle_after_2q_linear_axes={"L": 0.8, "Z": 0.2})
ARMS = {  # name: (noise, leakage-reduction circuit)
    "full": (FULL, False),
    "full_lru": (FULL, True),
    "gate_leak_only": (dict(FULL, idle_after_2q_linear_axes={"Z": 1.0}), False),
    "leak_as_depol": (dict(FULL, leak2depolar=True), False),
    "pauli_only": (dict(FULL, p1_emission_ratio=0.0, p2_emission_ratio=0.0, idle_after_2q_linear_axes={"Z": 1.0}), False),
}

def z_only(c):
    """RX -> R H, MX -> H M, so the stim circuit and the QASM hold the same gates (and get the same gate noise)."""
    out = stim.Circuit()
    for i in c:
        t = i.targets_copy()
        if i.name == "RX": out.append("R", t); out.append("H", t)
        elif i.name == "MX": out.append("H", t); out.append("M", t)
        else: out.append(i)
    return out

def circuit(d, basis, lru):
    """Stim rotated memory, d rounds. lru: before every round after the first, move each data qubit onto a fresh one."""
    c = stim.Circuit.generated("surface_code:rotated_memory_%s" % basis, distance=d, rounds=d).flattened()
    c = z_only(c)
    if not lru:
        return c
    used = sorted({t.value for i in c if i.name in ("R", "H", "CX", "M", "MR") for t in i.targets_copy()})
    final = [i for i in c if i.name == "M"][-1]
    data = [t.value for t in final.targets_copy()]
    spare = {q: max(used) + 1 + k for k, q in enumerate(data)}
    where, free, out, pending = {q: q for q in data}, dict(spare), stim.Circuit(), False
    seen, total = 0, sum(1 for i in c if i.name == "MR")
    for i in c:
        n, t = i.name, i.targets_copy()
        if n in ("R", "H", "CX", "M", "MR"):
            if pending and n != "M":
                for q in data:
                    a, b = where[q], free[q]
                    out.append("R", [b]); out.append("CX", [a, b]); out.append("CX", [b, a]); out.append("R", [a])
                    where[q], free[q] = b, a
                    out.append("TICK")
            pending = False
            out.append(n, [where.get(x.value, x.value) for x in t], i.gate_args_copy())
            if n == "MR":
                seen += 1
                pending = seen < total      # no move after the last round
        else:
            out.append(i)
    return out

def proxy_graph_circuit(c):
    """Leakage-blind matching graph: Pauli approximation of the same rates."""
    out = stim.Circuit()
    for ins in c:
        n, t = ins.name, ins.targets_copy()
        if n in ("M", "MR"): out.append("X_ERROR", t, (PM0 + PM1) / 2)
        out.append(ins)
        if n == "H": out.append("DEPOLARIZE1", t, P1 * 0.75)
        elif n == "CX":
            out.append("DEPOLARIZE2", t, P2 * 15 / 16)
            out.append("Z_ERROR", t, PMEM)
    return out
