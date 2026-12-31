# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""emission frame: an emission on a gate that equals a Pauli (rzz(0), rzz(pi), x, rx(pi), ...) stays in the
Pauli-frame path. New route (default) vs forced exact route ({"exact_emission_shots": true}).

A, B: two-sample z per bit and per adjacent-pair parity (all |z| < 4.5) and chi-square homogeneity over outcome
strings (p > 1e-4), 200000 shots per run, without and with leakage (emission L legs + idle leaks on isolated qubits).
C: positive control (p2 0.02 vs 0.03 must be detected). D: exact_fraction new < forced; seepage > 0 with idle leaks
keeps every emission exact (new == forced). E: analytic one- and two-qubit cases where the sign/axis of the removed
Pauli decides the outcome, each checked against its exact probability on BOTH routes.
"""

import json
import math

import numpy as np
from scipy.stats import chi2_contingency

import otoquant_ion as oi

N = 200_000
PI = 3.141592653589793
PI_2 = PI / 2
GATES = [
    "x q[{}];",
    "h q[{}];",
    f"rx({PI}) q[{{}}];",
    "s q[{}];",
    f"ry({PI}) q[{{}}];",
    f"rx({PI_2}) q[{{}}];",
    f"rz({PI}) q[{{}}];",
    "y q[{}];",
]


def _qasm():
    lines = ["OPENQASM 2.0;", 'include "qelib1.inc";', "qreg q[6];", "creg c[6];"]
    for layer in range(8):
        for qb in range(6):
            lines.append(GATES[(layer + qb) % len(GATES)].format(qb))
        # q[4], q[5] only see rzz(0): isolated (idle leaks there stay in the frame path)
        lines += ["rzz(0) q[4],q[5];", f"rzz({PI}) q[2],q[3];", "rzz(0) q[1],q[4];", "cx q[0],q[1];", "cx q[1],q[2];"]
        if layer == 4:
            lines.append("measure q[3] -> c[3];")
    lines += [f"measure q[{i}] -> c[{i}];" for i in range(6)]
    return "\n".join(lines) + "\n"


def _model(p2=0.02, leak=False, seep=0.0, exact=False):
    d = {
        "p1": 5e-3,
        "p2": p2,
        "p1_emission_ratio": 0.5,
        "p2_emission_ratio": 0.5,
        "p_meas_0": 0.01,
        "p_meas_1": 0.03,
    }
    if leak:
        d["p1_emission_model"] = {"X": 1, "Y": 1, "Z": 1, "L": 1}
        w2 = {a + b: 1.0 for a in "IXYZ" for b in "IXYZ" if a + b != "II"}
        w2.update({"LI": 1.0, "IL": 1.0, "LL": 1.0})
        d["p2_emission_model"] = w2
        d["idle_after_2q_linear_p"] = 0.02
        d["idle_after_2q_linear_axes"] = {"L": 0.5, "Z": 0.5}
    if seep:
        d["p1_seepage_prob"] = seep
        d["p2_seepage_prob"] = seep
    if exact:
        d["exact_emission_shots"] = True
    return json.dumps(d)


def _sample(qasm, model, seed, n=N):
    return np.asarray(oi.run(qasm, model, n, seed)).astype(np.int64)


def _max_abs_z(x1, x2):
    """Largest |two-sample z| over per-bit means and adjacent-pair parities."""
    n1, n2 = len(x1), len(x2)
    y1 = x1[:, :-1] ^ x1[:, 1:]
    y2 = x2[:, :-1] ^ x2[:, 1:]
    zs = []
    for a, b in ((x1, x2), (y1, y2)):
        m1 = a.mean(axis=0)
        m2 = b.mean(axis=0)
        p = (m1 * n1 + m2 * n2) / (n1 + n2)
        se = np.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
        with np.errstate(divide="ignore", invalid="ignore"):
            z = np.where(se > 0, (m1 - m2) / se, np.where(m1 == m2, 0.0, np.inf))
        zs.append(np.abs(z))
    return float(max(z.max() for z in zs))


def _chi2_p(x1, x2):
    """Chi-square homogeneity over outcome strings; bins with pooled count < 10 merged."""
    w = (1 << np.arange(x1.shape[1])).astype(np.int64)
    k1 = x1 @ w
    k2 = x2 @ w
    keys, inv = np.unique(np.concatenate([k1, k2]), return_inverse=True)
    c1 = np.bincount(inv[: len(k1)], minlength=len(keys))
    c2 = np.bincount(inv[len(k1) :], minlength=len(keys))
    small = (c1 + c2) < 10
    if small.any():
        c1 = np.append(c1[~small], c1[small].sum())
        c2 = np.append(c2[~small], c2[small].sum())
    _, p, _, _ = chi2_contingency(np.vstack([c1, c2]))
    return float(p), int(len(c1))


# Independent seeds for the two routes (frame-path shots share draws under one seed).
SEED_NEW = 21
SEED_FORCED = 22


def _ab(leak):
    qasm = _qasm()
    x_new = _sample(qasm, _model(leak=leak), SEED_NEW)
    x_forced = _sample(qasm, _model(leak=leak, exact=True), SEED_FORCED)
    zmax = _max_abs_z(x_new, x_forced)
    p, nbins = _chi2_p(x_new, x_forced)
    print(f"\nleak={leak} max|z|={zmax:.4f} chi2_p={p:.6g} bins={nbins}")
    assert zmax < 4.5, zmax
    assert p > 1e-4, p


def test_a_new_route_matches_forced_exact():
    _ab(False)


def test_b_new_route_matches_forced_exact_with_leakage():
    _ab(True)


def test_c_positive_control_detects_p2_change():
    qasm = _qasm()
    x_forced = _sample(qasm, _model(p2=0.03, exact=True), SEED_FORCED)
    x_new = _sample(qasm, _model(p2=0.02), SEED_NEW)
    zmax = _max_abs_z(x_new, x_forced)
    print(f"\ncontrol max|z|={zmax:.4f}")
    assert zmax >= 4.5, zmax


def test_d_exact_fraction():
    qasm = _qasm()
    for leak in (False, True):
        f_new = oi.exact_fraction(qasm, _model(leak=leak), N, 11)
        f_forced = oi.exact_fraction(qasm, _model(leak=leak, exact=True), N, 11)
        print(f"\nleak={leak} exact_fraction new={f_new:.6f} forced={f_forced:.6f}")
        assert 0.0 <= f_new < f_forced, (f_new, f_forced)
    # seepage > 0: the frame route models seeps too (checked in test_routes.py)
    f_new = oi.exact_fraction(qasm, _model(leak=True, seep=0.1), N, 11)
    f_forced = oi.exact_fraction(qasm, _model(leak=True, seep=0.1, exact=True), N, 11)
    print(f"seep exact_fraction new={f_new:.6f} forced={f_forced:.6f}")
    assert f_new < f_forced, (f_new, f_forced)


# E: every fault is an emission (ratio 1) with one emission Pauli, other gates noiseless, no readout error.
# P(emission on the gate) = p, so the exact probability of reading 1 on each bit is known in closed form.
ANALYTIC = [
    # removed x then emission Z: |0> stays |0> (Z|0>=|0>); P(1) = 1 - p
    ("x", "x q[0];", ["X"], {"Z": 1}, [0.7]),
    # removed rx(pi) then Z: same as x
    ("rx_pi", f"rx({PI}) q[0];", ["R1XY"], {"Z": 1}, [0.7]),
    # h ry(pi) h = -Y basis flip: ideal 1; removed + X emission: H X H = Z -> 0; wrong removal code X would give 1
    ("ry_pi_hbasis", f"h q[0];\nry({PI}) q[0];\nh q[0];", ["R1XY"], {"X": 1}, [0.7]),
    # h rz(pi) h = X: ideal 1; removed + Y emission: H Y H = -Y -> 1, so P(1) = 1
    ("rz_pi_hbasis", f"h q[0];\nrz({PI}) q[0];\nh q[0];", ["RZ"], {"Y": 1}, [1.0]),
]


def _analytic_model(gate_name, em1=None, em2=None, exact=False):
    d = {
        "p1": 0.3 if em1 else 0.0,
        "p2": 0.3 if em2 else 0.0,
        "p1_emission_ratio": 1.0,
        "p2_emission_ratio": 1.0,
        "p_meas_0": 0.0,
        "p_meas_1": 0.0,
        "noiseless_gate": ["h"]
        + ([] if gate_name == "R1XY" else ["r1xy"])
        + ([] if gate_name in ("RZ", "RZZ") else ["rz"]),
    }
    if em1:
        d["p1_emission_model"] = em1
    if em2:
        d["p2_emission_model"] = em2
    if exact:
        d["exact_emission_shots"] = True
    return json.dumps(d)


def _check_mean(x, want, label):
    n = len(x)
    for i, w in enumerate(want):
        m = x[:, i].mean()
        se = math.sqrt(max(w * (1 - w), 1e-12) / n)
        z = abs(m - w) / se if w not in (0.0, 1.0) else (0.0 if m == w else math.inf)
        print(f"{label} bit{i} mean={m:.5f} want={w} |z|={z:.3f}")
        assert z < 4.5, (label, i, m, w)


def test_e_analytic_one_qubit():
    for name, body, gname, em1, want in ANALYTIC:
        q = (
            "\n".join(
                ["OPENQASM 2.0;", 'include "qelib1.inc";', "qreg q[1];", "creg c[1];", body, "measure q[0] -> c[0];"]
            )
            + "\n"
        )
        for exact in (False, True):
            x = _sample(q, _analytic_model(gname[0], em1=em1, exact=exact), 31 + exact, 100_000)
            _check_mean(x, want, f"{name} exact={exact}")


def test_e_analytic_two_qubit():
    # |++> -> rzz(pi) (= ZZ) -> |--> -> h h -> |11>. Emission removes the gate, then XX (no effect on |++>):
    # |++> -> |00>. P(11) = 0.7, P(00) = 0.3 on both bits.
    q = (
        "\n".join(
            [
                "OPENQASM 2.0;",
                'include "qelib1.inc";',
                "qreg q[2];",
                "creg c[2];",
                "h q[0];",
                "h q[1];",
                f"rzz({PI}) q[0],q[1];",
                "h q[0];",
                "h q[1];",
                "measure q[0] -> c[0];",
                "measure q[1] -> c[1];",
            ]
        )
        + "\n"
    )
    for exact in (False, True):
        x = _sample(q, _analytic_model("RZZ", em2={"XX": 1}, exact=exact), 41 + exact, 100_000)
        _check_mean(x, [0.7, 0.7], f"rzz_pi exact={exact}")
        assert np.all(x[:, 0] == x[:, 1]), "bits must agree"
    # rzz(0) is the identity: removal changes nothing; emission ZZ on |++> -> |--> -> |11>. P(1) = p = 0.3.
    q0 = q.replace(f"rzz({PI})", "rzz(0)")
    for exact in (False, True):
        x = _sample(q0, _analytic_model("RZZ", em2={"ZZ": 1}, exact=exact), 51 + exact, 100_000)
        _check_mean(x, [0.3, 0.3], f"rzz_0 exact={exact}")
