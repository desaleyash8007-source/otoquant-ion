# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Input from outside: mistakes must raise a normal Python error, never stop or freeze the process."""

import json
import multiprocessing as mp
import re
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pytest
import otoquant_ion as oi

H = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[2];\ncreg c[2];\n'
OK = H + "h q[0];\ncx q[0],q[1];\nmeasure q -> c;\n"
M = '{"p1":0.01,"p2":0.01}'
CIRCUITS = [
    "",
    "OPENQASM 2.0;",
    "OPENQASM 3.0;",
    "qreg q[1];h q[0];",
    "OPENQASM 2.0;qreg q]2[;",
    "OPENQASM 2.0;qreg q[99999999999];",
    "OPENQASM 2.0;qreg q[18446744073709551615];qreg r[2];",
    "OPENQASM 2.0;qreg q[1];creg c[99999999999999];",
    H + "h q]0[;",
    H + "h q[2];",
    H + "h q[0]",
    H + "h r[0];",
    H + "cx q[0],q[0];",
    H + "cx q[0];",
    H + "barrier r;",
    H + "qreg q[3];",
    H + "creg q[3];",
    H + "t q[0];",
    H + "if(c==1) x q[0];",
    H + "gate g a { h a; }",
    H + "measure q;",
    H + "creg d[3];measure q->d;",
    H + "rz(pi/4) q[0];",
    H + "rz(1/0) q[0];",
    H + "rz(0/0) q[0];",
    H + "rz(1e400) q[0];",
    H + "rz(1e300*pi) q[0];",
    H + "rz(" + "(" * 200000 + "pi" + ")" * 200000 + ") q[0];",
    H + "rz(" + "-" * 400000 + "pi) q[0];",
    H + "h q[0];\0",
    H + "\u03c0 q[0];",
]
MODELS = [
    "",
    "[]",
    '{"p1":',
    '{"p3":1}',
    '{"p1":1.5}',
    '{"p2":-0.1}',
    '{"p1":NaN}',
    '{"p1":1e999}',
    '{"p1":"x"}',
    '{"p1":null}',
    '{"p1":0.1,"scale":-1}',
    '{"p1":0.1,"scale":1e9}',
    '{"p1":0.1,"p1_emission_ratio":5}',
    '{"p_meas_0":2}',
    '{"p_prep":-1}',
    '{"p1_pauli_model":{"X":-1,"Y":3}}',
    '{"p1_pauli_model":{}}',
    '{"p2_pauli_model":{"XXX":1}}',
    '{"max_2q_per_round":0}',
    '{"p2":0.1,"angle_a":-5}',
    '{"idle_after_2q_linear_axes":{"Q":1}}',
    '{"p1":' + "[" * 100000 + "]" * 100000 + "}",
    '{"_mutant":1}',
]


@pytest.mark.parametrize("q", CIRCUITS, ids=range(len(CIRCUITS)))
def test_bad_circuit(q):
    for f in (
        lambda: oi.Sampler(q, M),
        lambda: oi.run(q, M, 10, 1),
        lambda: oi.run_packed(q, M, 10, 1),
        lambda: oi.exact_fraction(q, M, 10, 1),
        lambda: oi.route(q, M, 10, 1),
        lambda: oi.replay_check(q, M, 10, 1),
    ):
        with pytest.raises(ValueError):
            f()


@pytest.mark.parametrize("m", MODELS, ids=range(len(MODELS)))
def test_bad_model(m):
    for f in (
        oi.Sampler,
        lambda q, m: oi.run(q, m, 10, 1),
        lambda q, m: oi.exact_fraction(q, m, 10, 1),
        lambda q, m: oi.route(q, m, 10, 1),
        lambda q, m: oi.replay_check(q, m, 10, 1),
    ):
        with pytest.raises(ValueError):
            f(OK, m)


def test_bad_shots_and_seed():
    s = oi.Sampler(OK, M)
    assert s.sample(0, 1).shape == (0, 2) and s.sample(1, 2**64 - 1).shape == (1, 2)
    for n in (-1, 2**64):
        with pytest.raises(OverflowError):
            s.sample(n, 1)
        with pytest.raises(OverflowError):
            s.sample(1, n)
    with pytest.raises(TypeError):
        s.sample(1.5, 1)
    for n in (2**62, 2**63, 2**64 - 1):  # more than any address space
        for packed in (False, True):
            with pytest.raises((ValueError, MemoryError)):
                s.sample(n, 1, packed)
    for f in (oi.exact_fraction, oi.route, oi.replay_check):
        for n in (0, 2**62):
            with pytest.raises(ValueError):
                f(OK, M, n, 1)


def test_edges():
    assert re.fullmatch(r"\d+\.\d+\.\d+", oi.__version__)
    assert np.array_equal(oi.run(OK.replace("\n", "\r\n"), M, 1000, 1), oi.run(OK, M, 1000, 1))
    a = oi.run(OK, M, 100000, 1)  # the same seed gives the same first shots, packed or not, and rows are 0 or 1
    assert a.max() == 1 and np.array_equal(
        a, np.unpackbits(oi.run_packed(OK, M, 100000, 1), axis=1, count=2, bitorder="little")
    )
    r = oi.run("OPENQASM 2.0;qreg q[1];creg c[1];measure q->c;", '{"p_meas_0":1}', 1000, 1)
    assert r.min() == 1
    assert (oi.run("OPENQASM 2.0;qreg q[1000];creg c[1000];x q;measure q->c;", "{}", 10, 1) == 1).all()


def test_result_outlives_sampler():
    s = oi.Sampler(OK, M)
    a = s.sample(2_000_000, 1)
    want = a.copy()
    b = s.sample(2_000_000, 2)
    del s
    assert np.array_equal(a, want) and not np.array_equal(a, b)
    v = a[5:]
    del a, b
    assert np.array_equal(v, want[5:])


def test_shared_between_threads():
    s = oi.Sampler(
        OK,
        json.dumps(
            dict(
                p1=0.01,
                p2=0.02,
                p1_emission_ratio=0.3,
                p2_emission_ratio=0.4,
                idle_after_2q_linear_p=0.02,
                idle_after_2q_linear_axes=dict(L=1.0),
            )
        ),
    )
    want = [s.sample(1_200_000, k).copy() for k in range(8)]
    with ThreadPoolExecutor(8) as ex:
        for _ in range(3):
            assert all(np.array_equal(x, y) for x, y in zip(want, ex.map(lambda k: s.sample(1_200_000, k), range(8))))


S = oi.Sampler(OK, M)


def _child(k):
    return int(S.sample(200000, k).sum()) + int(oi.run(OK, M, 1000, k).sum())


@pytest.mark.skipif(sys.platform != "linux", reason="fork")
def test_forked_processes():
    want = [_child(k) for k in range(6)]  # the parent has worker threads now; a forked child does not have them
    with mp.get_context("fork").Pool(3) as p:
        assert p.map_async(_child, range(6)).get(60) == want


HDR = 'OPENQASM 2.0;include "qelib1.inc";'


def test_tiny_chances_end():
    q = HDR + "qreg q[2];creg c[2];cx q[0],q[1];measure q->c;"
    for m in ({"p1": 1e-17, "p2": 1e-17}, {"p2": 5e-324}, {"idle_after_2q_sin2_p": 0.5, "scale": 4}):
        for x in ({}, {"exact_leak_shots": True}):
            assert oi.run(q, json.dumps({**m, **x}), 5000, 1).sum() == 0


def test_replay_needs_own_bits():
    q = HDR + "qreg q[1];creg c[1];x q[0];measure q[0]->c[0];reset q[0];measure q[0]->c[0];"
    with pytest.raises(ValueError, match="more than once"):
        oi.replay_check(q, '{"p1":0.5,"p1_emission_ratio":1}', 100, 1)


def test_exact_keys_in_reports():
    q = HDR + "qreg q[1];creg c[1];x q[0];measure q->c;"
    m = '{"p1":0.5,"p1_emission_ratio":1,"exact_emission_shots":true}'
    cert, covered, pattern, tableau = oi.route(q, m, 10000, 1)
    assert (cert, covered, pattern) == (False, 0, 0) and 4500 < tableau < 5500
    with pytest.raises(ValueError, match="fast route"):
        oi.replay_check(q, m, 100, 1)


def test_scale_covers_idle_rounds():
    q = (
        HDR
        + "qreg q[6];creg c[6];h q;cx q[0],q[1];cx q[2],q[3];cx q[4],q[5];cx q[0],q[1];cx q[2],q[3];cx q[4],q[5];h q;measure q->c;"
    )
    m = {"idle_round_p": 0.3, "max_2q_per_round": 1}
    assert oi.run(q, json.dumps(m), 5000, 1).any()
    for k in ("scale", "idle_scale"):
        assert not oi.run(q, json.dumps({**m, k: 0}), 5000, 1).any()


def test_too_much_noise_is_an_error():
    q = HDR + "qreg q[2];creg c[2];" + "x q[0];" * 5000 + "measure q->c;"
    for f in (oi.exact_fraction, oi.route, oi.replay_check):
        with pytest.raises(ValueError, match="too many shots"):
            f(q, '{"p1":0.1}', 10_000_000, 1)
    with pytest.raises(ValueError, match="too much noise"):
        oi.Sampler(HDR + "qreg q[2];creg c[2];" + "x q[0];" * 30000 + "measure q->c;", '{"p1":1}')
    with pytest.raises(ValueError, match="crosstalk"):
        oi.Sampler(HDR + "qreg q[16384];creg c[1];reset q;reset q;measure q[0]->c[0];", '{"prep_crosstalk_p":0.001}')
