import json, sys, time, re, numpy as np, pymatching, stim, otoquant_ion as oi
from common import *

def graph(c):
    return pymatching.Matching.from_detector_error_model(proxy_graph_circuit(c).detector_error_model(decompose_errors=True))

def errors(rec, conv, mt):
    det, obs = conv.convert(measurements=rec, separate_observables=True)
    return int((mt.decode_batch(det)[:, 0] != obs[:, 0]).sum())

def z(a, b, n):
    p = (a + b) / (2 * n)
    return 0.0 if p == 0 else (a - b) / n / (2 * p * (1 - p) / n) ** 0.5

def g1():
    bad = 0
    for d in (3, 5, 7, 9, 11):
        for basis in "zx":
            for lru in (False, True):
                c = circuit(d, basis, lru)
                det, obs = c.compile_m2d_converter().convert(measurements=oi.Sampler(to_qasm(c), "{}").sample(2000, seed=1).astype(bool), separate_observables=True)
                bad += int(det.sum()) + int(obs.sum())
    print("G1 fired:", bad, "PASS" if bad == 0 else "FAIL", flush=True)

def stim_pauli(c, pm):
    out = stim.Circuit()
    for ins in c:
        n, t = ins.name, ins.targets_copy()
        if n in ("M", "MR"): out.append("X_ERROR", t, pm)
        out.append(ins)
        if n == "H": out.append("DEPOLARIZE1", t, P1 * 0.75)
        elif n == "CX":
            out.append("DEPOLARIZE2", t, P2 * 15 / 16)
            out.append("Z_ERROR", t, PMEM)
    return out

def g2():
    # p1/p2 in this model are total fault chances with a uniform choice over the 3 / 15 non-identity Paulis
    noise = dict(ARMS["pauli_only"][0], p_meas_0=1.2e-3, p_meas_1=1.2e-3)
    n = 2_000_000
    for d in (3, 5):
        for basis in "zx":
            c = circuit(d, basis, False); conv = c.compile_m2d_converter(); mt = graph(c)
            a = errors(oi.Sampler(to_qasm(c), json.dumps(noise)).sample(n, seed=11).astype(bool), conv, mt)
            sc = stim.Circuit()
            src = circuit(d, basis, False)
            for ins in src:
                nm, t = ins.name, ins.targets_copy()
                if nm in ("M", "MR"): sc.append("X_ERROR", t, 1.2e-3)
                sc.append(ins)
                if nm == "H": sc.append("DEPOLARIZE1", t, P1)
                elif nm == "CX":
                    sc.append("DEPOLARIZE2", t, P2)
                    sc.append("Z_ERROR", t, PMEM)
            det, obs = sc.compile_detector_sampler(seed=12).sample(n, separate_observables=True)
            b = int((mt.decode_batch(det)[:, 0] != obs[:, 0]).sum())
            print("G2 d%d %s ours %d stim %d z %.2f %s" % (d, basis, a, b, z(a, b, n), "PASS" if abs(z(a, b, n)) < 3.5 else "FAIL"), flush=True)

if __name__ == "__main__":
    g1(); g2()
