# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""leak frame: idle leaks on isolated qubits stay in the Pauli-frame path.

New route (default) vs forced exact route ({"exact_leak_shots": true}), same model, 200000 shots per run.
Checks: two-sample z per bit and per adjacent-pair parity (all |z| < 4.5), chi-square homogeneity over
outcome strings (p > 1e-4). Positive control: forced exact at idle 0.03 vs new route at 0.02 must be detected.
Also: exact_fraction new < forced; circuit with no two-qubit gates gives exact_fraction == 0.
"""

import json

import numpy as np
from scipy.stats import chi2_contingency

import otoquant_ion as oi

N = 200_000
PI_2 = 1.5707963267948966
GATES = [
    "h q[{}];",
    "s q[{}];",
    "x q[{}];",
    "sdg q[{}];",
    f"rx({PI_2}) q[{{}}];",
    f"ry({PI_2}) q[{{}}];",
]


def _qasm(with_cx=True):
    lines = ["OPENQASM 2.0;", 'include "qelib1.inc";', "qreg q[6];", "creg c[6];"]
    for layer in range(8):
        for qb in range(6):
            lines.append(GATES[(layer + qb) % 6].format(qb))
        lines += ["rzz(0) q[3],q[4];", "rzz(0) q[4],q[5];", "rzz(0) q[5],q[3];"]
        if with_cx:
            lines += ["cx q[0],q[1];", "cx q[1],q[2];"]
        if layer == 4:
            lines.append("measure q[3] -> c[3];")
    lines += [f"measure q[{i}] -> c[{i}];" for i in range(6)]
    return "\n".join(lines) + "\n"


def _model(idle_p=0.02, exact=False):
    d = {
        "p1": 2e-3,
        "p2": 1e-2,
        "p1_emission_ratio": 0.0,
        "p2_emission_ratio": 0.0,
        "p_meas_0": 0.01,
        "p_meas_1": 0.03,
        "idle_after_2q_linear_p": idle_p,
        "idle_after_2q_linear_axes": {"L": 0.5, "Z": 0.5},
    }
    if exact:
        d["exact_leak_shots"] = True
    return json.dumps(d)


def _sample(qasm, model, seed):
    return np.asarray(oi.run(qasm, model, N, seed)).astype(np.int64)


def _max_abs_z(x1, x2):
    """Largest |two-sample z| over per-bit means and adjacent-pair parities."""
    y1 = x1[:, :-1] ^ x1[:, 1:]
    y2 = x2[:, :-1] ^ x2[:, 1:]
    zs = []
    for a, b in ((x1, x2), (y1, y2)):
        m1 = a.mean(axis=0)
        m2 = b.mean(axis=0)
        p = (m1 + m2) / 2
        se = np.sqrt(p * (1 - p) * 2 / N)
        with np.errstate(divide="ignore", invalid="ignore"):
            z = np.where(se > 0, (m1 - m2) / se, np.where(m1 == m2, 0.0, np.inf))
        zs.append(np.abs(z))
    return float(max(z.max() for z in zs))


def _chi2_p(x1, x2):
    """Chi-square homogeneity over outcome strings; bins with pooled count < 10 (expected < 5 per sample) merged."""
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


# Independent samples: new route seed 11, forced exact seed 12. (Same seed for both routes makes ~47% of
# shots identical, because the frame-path shots share draws, so the two-sample tests would not be valid.)
SEED_NEW = 11
SEED_FORCED = 12


def test_a_new_route_matches_forced_exact():
    qasm = _qasm()
    x_new = _sample(qasm, _model(0.02), SEED_NEW)
    x_forced = _sample(qasm, _model(0.02, exact=True), SEED_FORCED)
    zmax = _max_abs_z(x_new, x_forced)
    p, nbins = _chi2_p(x_new, x_forced)
    print(f"\nnew seed={SEED_NEW} forced seed={SEED_FORCED} max|z|={zmax:.4f} chi2_p={p:.6g} bins={nbins}")
    assert zmax < 4.5, zmax
    assert p > 1e-4, p


def test_b_positive_control_detects_idle_change():
    qasm = _qasm()
    x_forced = _sample(qasm, _model(0.03, exact=True), SEED_FORCED)
    x_new = _sample(qasm, _model(0.02), SEED_NEW)
    zmax = _max_abs_z(x_new, x_forced)
    print(f"\ncontrol new seed={SEED_NEW} forced(0.03) seed={SEED_FORCED} max|z|={zmax:.4f}")
    assert zmax >= 4.5, zmax


def test_c_exact_fraction_between_zero_and_forced():
    qasm = _qasm()
    f_new = oi.exact_fraction(qasm, _model(0.02), N, 11)
    f_forced = oi.exact_fraction(qasm, _model(0.02, exact=True), N, 11)
    print(f"\nexact_fraction new={f_new:.6f} forced={f_forced:.6f}")
    assert 0.0 <= f_new < f_forced, (f_new, f_forced)  # the frame route (route.rs) may need none


def test_d_all_isolated_has_no_exact_shots():
    qasm = _qasm(with_cx=False)
    f = oi.exact_fraction(qasm, _model(0.02), N, 11)
    print(f"\nall-isolated exact_fraction={f:.6f}")
    assert f == 0.0, f
