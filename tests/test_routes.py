# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""frame route (route.rs): removed gates, leaks and seeps without a per-shot tableau.

1. Replay: every frame-route shot is rebuilt in a tableau with the same events and its recorded outcomes forced; a
   deterministic outcome that disagrees is a mismatch. Zero tolerance. Control: a damaged certificate must be caught.
2. Distribution: new route vs the per-shot tableau route ({"exact_emission_shots": true}): chi-square over whole outcome
   strings and |z| over all bits and pair parities. Control: emission ratio 0.45 vs 0.60 must be detected.
"""

import json
import random

import numpy as np
import pytest
import stim
from scipy.stats import chi2_contingency

import otoquant_ion as oi


def qasm(n, nc, ops):
    return f'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[{n}];\ncreg c[{nc}];\n' + "\n".join(ops)


def surface(d, r, native=False, basis="z"):
    c = stim.Circuit.generated(f"surface_code:rotated_memory_{basis}", distance=d, rounds=r).flattened().without_noise()
    qs = sorted({t.value for i in c for t in i.targets_copy() if t.is_qubit_target})
    ix = {q: k for k, q in enumerate(qs)}
    o = []
    n = 0
    for i in c:
        t = [ix[x.value] for x in i.targets_copy() if x.is_qubit_target]
        if i.name == "R":
            o += [f"reset q[{a}];" for a in t]
        elif i.name == "RX":
            o += [f"reset q[{a}];h q[{a}];" for a in t]
        elif i.name == "H":
            o += [f"h q[{a}];" for a in t]
        elif i.name == "CX":
            for a, b in zip(t[::2], t[1::2]):
                if native:
                    o += [f"h q[{b}];", f"rzz(pi/2) q[{a}],q[{b}];", f"sdg q[{a}];", f"sdg q[{b}];", f"h q[{b}];"]
                else:
                    o.append(f"cx q[{a}],q[{b}];")
        elif i.name in ("M", "MR", "MX"):
            for a in t:
                if i.name == "MX":
                    o.append(f"h q[{a}];")
                o.append(f"measure q[{a}] -> c[{n}];")
                n += 1
            if i.name == "MR":
                o += [f"reset q[{a}];" for a in t]
        elif i.name in ("TICK", "DETECTOR", "OBSERVABLE_INCLUDE", "QUBIT_COORDS", "SHIFT_COORDS"):
            pass
        else:
            raise SystemExit(i.name)
    return c, qasm(len(qs), n, o), len(qs)


def rand(n, k, seed, css=False, native=False, meas=True):
    g = random.Random(seed)
    o = []
    nc = 0
    for _ in range(k):
        r = g.random()
        q = g.randrange(n)
        p = g.choice([x for x in range(n) if x != q])
        if r < 0.4:
            o.append(
                f"cx q[{q}],q[{p}];"
                if not native
                else g.choice(["rzz(pi/2)", "rzz(pi)", "rzz(0)", "rzz(-pi/2)"]) + f" q[{q}],q[{p}];"
            )
        elif r < 0.75:
            o.append(
                g.choice(
                    ["x", "y", "z"]
                    if css
                    else ["h", "s", "sdg", "x", "y", "z", "rx(pi/2)", "ry(pi/2)", "ry(-pi/2)", "rz(pi/2)"]
                )
                + f" q[{q}];"
            )
        elif meas and r < 0.88:
            o.append(f"measure q[{q}] -> c[{nc}];")
            nc += 1
        elif meas:
            o.append(f"reset q[{q}];")
            if g.random() < 0.5:
                o.append(f"h q[{q}];")
    for q in range(n):
        o.append(f"measure q[{q}] -> c[{nc}];")
        nc += 1
    return qasm(n, nc, o)


def _models_replay():
    EM = dict(p1=0.02, p2=0.05, p1_emission_ratio=0.6, p2_emission_ratio=0.6)
    LK = {
        **EM,
        "p1_emission_model": {"X": 0.3, "Z": 0.3, "L": 0.4},
        "p2_emission_model": {"XI": 0.2, "ZZ": 0.2, "LI": 0.2, "IL": 0.2, "LL": 0.1, "LX": 0.1},
    }
    SP = {**LK, "p1_seepage_prob": 0.7, "p2_seepage_prob": 0.7}
    SC = {**SP, "leakage_scale": 0.5}
    ID = {
        **SP,
        "idle_after_2q_linear_p": 0.03,
        "idle_after_2q_linear_axes": {"X": 0.2, "Y": 0.2, "Z": 0.2, "L": 0.4},
        "prep_leak_ratio": 0.5,
        "p_prep": 0.05,
    }
    M = dict(EM=EM, LK=LK, SP=SP, SC=SC, ID=ID)
    return M


def _models_chi():
    EM = dict(p1=0.03, p2=0.08, p1_emission_ratio=0.6, p2_emission_ratio=0.6, p_meas_0=0.02, p_meas_1=0.05, p_prep=0.03)
    LK = {
        **EM,
        "p1_emission_model": {"X": 0.3, "Z": 0.3, "L": 0.4},
        "p2_emission_model": {"XI": 0.2, "ZZ": 0.2, "LI": 0.2, "IL": 0.2, "LL": 0.1, "LX": 0.1},
    }
    SP = {**LK, "p1_seepage_prob": 0.7, "p2_seepage_prob": 0.7, "leakage_scale": 0.6}
    ID = {
        **SP,
        "idle_after_2q_linear_p": 0.03,
        "idle_after_2q_linear_axes": {"X": 0.2, "Y": 0.2, "Z": 0.2, "L": 0.4},
        "prep_leak_ratio": 0.5,
    }
    XT = {
        **SP,
        "idle_after_2q_linear_p": 0.02,
        "idle_after_2q_sin2_p": 0.02,
        "idle_round_p": 0.02,
        "max_2q_per_round": 1,
        "meas_crosstalk_p": 0.05,
        "prep_crosstalk_p": 0.05,
    }
    M = dict(EM=EM, LK=LK, SP=SP, ID=ID, XT=XT)
    return M


N = 200000


def key(a):
    k = np.zeros(len(a), np.uint64)
    for c in range(a.shape[1]):
        k = (k << np.uint64(1)) | a[:, c].astype(np.uint64)
    return k


def cmp(a, b):
    u, inv = np.unique(np.concatenate([key(a), key(b)]), return_inverse=True)
    t = np.stack([np.bincount(inv[: len(a)], minlength=len(u)), np.bincount(inv[len(a) :], minlength=len(u))]).astype(
        float
    )
    t = t[:, np.argsort(-t.sum(0))]
    big = t.sum(0) >= 20
    t = np.concatenate([t[:, big], t[:, ~big].sum(1, keepdims=True)], 1)
    t = t[:, t.sum(0) > 0]
    p = chi2_contingency(t)[1] if t.shape[1] > 1 else 1.0
    # all single bits and pair parities
    x = np.concatenate([a, b]).astype(np.int8)
    A = x[: len(a)]
    B = x[len(a) :]
    z = 0
    for i in range(A.shape[1]):
        for j in range(i, A.shape[1]):
            f = (A[:, i] ^ A[:, j] if i != j else A[:, i]).mean()
            g = (B[:, i] ^ B[:, j] if i != j else B[:, i]).mean()
            q = (f + g) / 2
            if 0 < q < 1:
                z = max(z, abs(f - g) / (q * (1 - q) * 2 / N) ** 0.5)
            elif f != g:
                z = 99
    return p, z


def _circuits(seeds):
    c = {f"surf{d}{b}r{r}": surface(d, r, False, b)[1] for d, r in ((3, 3), (3, 1), (5, 2)) for b in "zx"}
    c["surf3szz"] = surface(3, 2, True)[1]
    for s in seeds:
        c[f"rand{s}"] = rand(3 + s % 5, 40, s)
        c[f"css{s}"] = rand(3 + s % 5, 40, s, css=True)
        c[f"nat{s}"] = rand(3 + s % 4, 40, s, native=True)
    return c


@pytest.mark.parametrize("model", ["EM", "LK", "SP", "SC", "ID"])
def test_replay_no_mismatch(model):
    m = _models_replay()[model]
    checked = certified = 0
    for name, q in _circuits(range(40)).items():
        for extra in ({}, {"certificate": False}, {"certificate": False, "algebraic_reference": False}):
            used, det, bad = oi.replay_check(q, json.dumps({**m, **extra}), 600, 3)
            assert bad == 0, (name, extra, used, det, bad)
            checked += det
        certified += oi.route(q, json.dumps(m), 64, 3)[0]
    assert checked > 500_000 and certified > 20


def test_replay_control_damaged_certificate():
    m = json.dumps(_models_replay()["EM"])
    caught = [
        oi.replay_check(q, m, 600, 3, True)[2] > 0 for n, q in _circuits(range(20)).items() if n.startswith("rand")
    ]
    assert sum(caught) >= 15, caught


def test_surface_code_needs_no_tableau():
    q = surface(5, 5)[1]
    cert, covered, pattern, tableau = oi.route(q, json.dumps(_models_replay()["SP"]), 2000, 1)
    assert cert and covered > 1500 and pattern <= 0.05 * covered and tableau == 0


def test_native_surface_code_needs_few_reference_runs():
    # native ZZ circuits have no certificate: the algebraic test must settle nearly all shots at 0.2% / 0.5% gate error
    # (at 2% / 5% about 15% of the shots fall back to their own reference run)
    q = surface(5, 5, True)[1]
    em = {**_models_replay()["EM"], "p1": 0.002, "p2": 0.005}
    cert, covered, pattern, tableau = oi.route(q, json.dumps(em), 2000, 1)
    assert not cert and covered > 1500 and pattern <= 0.05 * covered and tableau == 0
    off = oi.route(q, json.dumps({**em, "algebraic_reference": False}), 2000, 1)
    assert off[1] == 0 and off[2] == covered + pattern


def test_distribution_vs_tableau_route():
    models = _models_chi()
    circuits = {"surf3": surface(3, 1)[1], "surf3szz": surface(3, 1, True)[1]}
    for s in range(100, 104):
        circuits[f"rand{s}"] = rand(5, 24, s)
        circuits[f"css{s}"] = rand(5, 24, s, css=True)
        circuits[f"nat{s}"] = rand(4, 24, s, native=True)
    ps, zs = [], []
    for q in circuits.values():
        for mn, m in models.items():
            if mn == "XT" and "reset" not in q:
                continue
            f = oi.run(q, json.dumps({**m, "exact_emission_shots": True}), N, 21)
            p, z = cmp(oi.run(q, json.dumps(m), N, 22), f)
            ps.append(p)
            zs.append(z)
    assert min(ps) > 1e-5 and max(zs) < 5.0, (min(ps), max(zs))
    lk = models["LK"]
    a = oi.run(circuits["css100"], json.dumps(lk), N, 1)
    b = oi.run(circuits["css100"], json.dumps({**lk, "p2_emission_ratio": 0.45, "exact_emission_shots": True}), N, 2)
    assert cmp(a, b)[0] < 1e-5


def _bits(q, m, shots, seed):
    return np.unpackbits(
        oi.run_packed(q, json.dumps(m), shots, seed),
        axis=1,
        bitorder="little",
        count=int(q.split("creg c[")[1].split("]")[0]),
    )


def test_packed_equals_unpacked():
    q = surface(3, 2)[1]
    m = _models_replay()["SP"]
    for shots in (1, 63, 4096, 5000):
        assert (_bits(q, m, shots, 5) == oi.run(q, json.dumps(m), shots, 5)).all()


def test_sampler_rates_closed_form():
    """Event sampler against exact probabilities, 1e8 trials per rate: count, Pauli split, and spread over positions."""
    n, shots = 50, 2_000_000
    meas = [f"measure q[{i}] -> c[{i}];" for i in range(n)]
    zs = []
    for p in (1e-5, 1e-3, 0.03, 0.4):
        b = _bits(qasm(n, n, meas), {"p_meas_0": p}, shots, 7)
        k = b.sum(axis=0, dtype=np.int64)
        zs.append((k.sum() - p * n * shots) / (p * (1 - p) * n * shots) ** 0.5)
        chi = ((k - p * shots) ** 2).sum() / (p * (1 - p) * shots)
        zs.append((chi - n) / (2 * n) ** 0.5)
        r = b.sum(axis=1, dtype=np.int64)  # position inside a block of 4096 shots must not matter
        g = r[: shots // 4096 * 4096].reshape(-1, 4096).sum(axis=0).reshape(64, 64).sum(axis=1)
        t = shots // 4096 * 64 * n
        zs.append((((g - p * t) ** 2).sum() / (p * (1 - p) * t) - 64) / 128**0.5)
    # two-qubit Pauli weights on |00>: P(q0 flips) and P(q1 flips) and P(both)
    w = {"XI": 0.1, "IY": 0.2, "XX": 0.3, "ZZ": 0.4}
    ops = [f"cx q[{2 * i}],q[{2 * i + 1}];" for i in range(n // 2)]
    b = _bits(qasm(n, n, ops + meas), {"p2": 0.01, "p2_pauli_model": w}, shots, 8)
    a0, a1 = b[:, ::2].astype(bool), b[:, 1::2].astype(bool)
    t = shots * (n // 2)
    for got, want in ((a0 & ~a1, 0.001), (~a0 & a1, 0.002), (a0 & a1, 0.003)):
        zs.append((got.sum() - want * t) / (want * (1 - want) * t) ** 0.5)
    print([round(float(z), 2) for z in zs])
    assert max(abs(z) for z in zs) < 4.5, zs


def test_prepared_sampler_equals_run():
    q = surface(3, 3)[1]
    for m in (dict(p1=0.002, p2=0.005), dict(p1=0.002, p2=0.005, parity_route=False), _models_replay()["SP"]):
        j = json.dumps(m)
        s = oi.Sampler(q, j)
        for N in (1, 100, 5000):
            assert np.array_equal(s.sample(N, 7), oi.run(q, j, N, 7))
            assert np.array_equal(s.sample(N, 7, packed=True), oi.run_packed(q, j, N, 7))


def test_parity_route_vs_frame_route():
    """Pauli-only shots: parity route vs frame route, chi-square over whole outcome strings. Control: p2 .05 vs .06."""
    ps = []
    P = dict(p1=0.02, p2=0.05, p1_emission_ratio=0.0, p2_emission_ratio=0.0, p_meas_0=0.01, p_meas_1=0.03)

    def table(a, b):
        w = 1 << np.arange(a.shape[1])
        x, y = (np.bincount(v.astype(np.int64) @ w, minlength=1 << a.shape[1]) for v in (a, b))
        k = x + y >= 20
        t = np.array([np.r_[x[k], x[~k].sum()], np.r_[y[k], y[~k].sum()]])
        t = t[:, t.sum(0) > 0]
        return chi2_contingency(t)[1] if t.shape[1] > 1 else 1.0

    for s in range(24):
        q = rand(3 + s % 3, 30, s, css=s % 3 == 0, native=s % 3 == 1, meas=False)
        N = 200000
        f = oi.run(q, json.dumps({**P, "parity_route": False}), N, 900 + s)
        ps.append(table(oi.run(q, json.dumps(P), N, 100 + s), f))
    assert min(ps) > 1e-4, ps
    c = table(oi.run(q, json.dumps({**P, "p2": 0.06}), N, 1), f)
    assert c < 1e-6, c


def test_result_memory_is_reused_safely():
    """The next call may take the memory of a released result, never of one that is still in use; old content never shows."""
    P = {"p1": 1e-3, "p1_emission_ratio": 0.0, "p2_emission_ratio": 0.0, "p_meas_0": 1e-3, "p_meas_1": 2e-3}
    q = (
        "OPENQASM 2.0;qreg q[40];creg c[40];h q[0];"
        + "".join(f"cx q[{i}],q[{i + 1}];" for i in range(39))
        + "measure q->c;"
    )
    for m in (
        {**P, "p2": 0.01},
        {**P, "p2": 0.01, "p2_emission_ratio": 0.5},
        {**P, "p2": 0.01, "exact_emission_shots": True, "exact_leak_shots": True},
    ):
        N = 300_000 if "exact_leak_shots" not in m else 60_000
        s = oi.Sampler(q, json.dumps(m))

        def fresh(seed, packed, shots=N, model=m):
            return oi.Sampler(q, json.dumps(model)).sample(shots, seed, packed)

        a = s.sample(N, 1, True)
        a0 = a.copy()
        at = a.ctypes.data
        b = s.sample(N, 2, True)
        assert b.ctypes.data != at and np.array_equal(a, a0)  # a is in use
        v = a[5:]
        del a
        c = s.sample(N, 3, True)
        assert c.ctypes.data != at and np.array_equal(v, a0[5:])  # a view keeps it
        del v
        d = s.sample(N, 2, True)
        assert np.array_equal(d, b) and np.array_equal(d, fresh(2, True))
        if N * 5 > 1 << 20:
            assert d.ctypes.data == at  # now it is reused
        d[:] = 255
        del d
        e = s.sample(N - 1000, 4, True)
        assert np.array_equal(e, fresh(4, True, N - 1000))
        e[:] = 255
        del b, c, e
        u = s.sample(N, 5)
        assert np.array_equal(u, fresh(5, False)) and u.max() == 1 and u.flags.writeable
        del s
        assert u.sum() == fresh(5, False).sum()  # results outlive the sampler
