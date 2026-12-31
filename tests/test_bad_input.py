# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Bad input from Python: clear exceptions, no crash and no hang.

Covers wrong Python types, broken OpenQASM, chances outside [0, 1], weights
that are negative/zero, huge shot counts, and unknown keys at every level.
The final test repeats representative cases in a child process with a timeout,
so a native crash or hang fails the test instead of taking pytest down.
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

import otoquant_ion as oi


H = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[2];\ncreg c[2];\n'
OK = H + "h q[0];\ncx q[0],q[1];\nmeasure q -> c;\n"
M = '{"p1":0.01,"p2":0.01}'


# ---------- wrong Python types ----------
@pytest.mark.parametrize(
    "call",
    [
        lambda: oi.Sampler(None, M),
        lambda: oi.Sampler(123, M),
        lambda: oi.Sampler(OK.encode(), M),
        lambda: oi.Sampler(OK, None),
        lambda: oi.Sampler(OK, {"p1": 0.1}),
        lambda: oi.Sampler(OK, M.encode()),
        lambda: oi.Sampler(OK, M, 1),
        lambda: oi.Sampler(),
        lambda: oi.run(None, M, 1, 1),
        lambda: oi.run(OK, {}, 1, 1),
        lambda: oi.run(OK, ["p1"], 1, 1),
        lambda: oi.run(OK, M, "1", 1),
        lambda: oi.run(OK, M, 1, "1"),
        lambda: oi.run(OK, M, 1.5, 1),
        lambda: oi.run_packed(OK, M, None, 1),
        lambda: oi.exact_fraction(OK, M, [], 1),
        lambda: oi.route(OK, M, 1, {}),
        lambda: oi.replay_check(OK, M, 1, 1, "spoil"),
        lambda: oi.reference_bits(None),
        lambda: oi.reference_bits(123),
        lambda: oi.Sampler(OK, M).sample("1", 1),
        lambda: oi.Sampler(OK, M).sample(1, "1"),
        lambda: oi.Sampler(OK, M).sample(1, 1, "packed"),
        lambda: oi.Sampler(OK, M).sample(1.0, 1),
        lambda: oi.Sampler(OK, M).sample(1, 1, extra=True),
    ],
    ids=range(25),
)
def test_wrong_types_raise_type_error(call):
    with pytest.raises(TypeError) as info:
        call()
    assert str(info.value)


# ---------- broken OpenQASM ----------
BROKEN_QASM = [
    "",
    "not qasm",
    "OPENQASM 3.0;qreg q[1];",
    "qreg q[1];h q[0];",
    'OPENQASM 2.0;include "qelib1.inc";qreg q[2];creg c[2];h q[0]',
    "OPENQASM 2.0;qreg q[2];creg c[2];t q[0];",
    "OPENQASM 2.0;qreg q[2];creg c[2];rx q[0];",
    "OPENQASM 2.0;qreg q[2];creg c[2];cx q[0],q[0];",
    "OPENQASM 2.0;qreg q[2];creg c[2];measure q -> c[0];",
    "OPENQASM 2.0;qreg q[2];creg c[2];measure q[0] -> c;",
    "OPENQASM 2.0;qreg q[2];qreg q[3];",
    "OPENQASM 2.0;qreg q[16385];",
    "OPENQASM 2.0;qreg q[2];creg c[2];h q[2];",
    "OPENQASM 2.0;qreg q[2];creg c[2];rz(pi/4) q[0];",
    "OPENQASM 2.0;qreg q[2];creg c[2];rz(1/0) q[0];",
    "OPENQASM 2.0;qreg q[2];creg c[2];h q[0;\0",
    "OPENQASM 2.0;qreg q[1];\u03c0 q[0];",
]


@pytest.mark.parametrize("qasm", BROKEN_QASM, ids=range(len(BROKEN_QASM)))
def test_broken_qasm_is_value_error(qasm):
    calls = [
        lambda q=qasm: oi.Sampler(q, "{}"),
        lambda q=qasm: oi.run(q, "{}", 10, 1),
        lambda q=qasm: oi.run_packed(q, "{}", 10, 1),
        lambda q=qasm: oi.exact_fraction(q, "{}", 10, 1),
        lambda q=qasm: oi.route(q, "{}", 10, 1),
        lambda q=qasm: oi.replay_check(q, "{}", 10, 1),
        lambda q=qasm: oi.reference_bits(q),
    ]
    for call in calls:
        with pytest.raises(ValueError) as info:
            call()
        assert str(info.value).strip()


# ---------- chances and weights ----------
CHANCE_KEYS = [
    "p1",
    "p2",
    "p_meas_0",
    "p_meas_1",
    "p_prep",
    "p1_emission_ratio",
    "p2_emission_ratio",
    "p1_seepage_prob",
    "p2_seepage_prob",
    "leakage_scale",
    "prep_leak_ratio",
    "idle_round_p",
    "idle_after_2q_linear_p",
    "idle_after_2q_sin2_p",
    "meas_crosstalk_p",
    "prep_crosstalk_p",
]


@pytest.mark.parametrize("key", CHANCE_KEYS)
@pytest.mark.parametrize("value", [-1e-12, -0.5, 1.000000001, 2.0])
def test_chances_outside_unit_interval_are_rejected(key, value):
    with pytest.raises(ValueError, match=key):
        oi.Sampler(OK, json.dumps({key: value}))


@pytest.mark.parametrize(
    "model",
    [
        {"scale": -1e-12},
        {"scale": -1.0},
        {"p1": 0.4, "scale": 3.0},
        {"p_meas_0": 0.5, "meas_scale": 3.0},
        {"p_prep": 0.5, "prep_scale": 3.0},
        {"average_p1": 0.7},
        {"average_p2": 0.9},
        {"p1": 0.1, "p1_scale": 20.0},
        {"idle_after_2q_sin2_p": 1.5},
        {"p1_pauli_model": {"X": -1.0, "Y": 3.0}},
        {"p1_pauli_model": {"X": 0.0, "Y": 0.0}},
        {"p1_emission_model": {"L": -1.0, "X": 2.0}},
        {"p2_pauli_model": {"IX": -1.0, "ZZ": 2.0}},
        {"p2_pauli_model": {"IX": 0.0, "ZZ": 0.0}},
        {"p2_emission_model": {"LL": -1.0, "XX": 2.0}},
        {"p1": 1.0, "p1_pauli_model": {"X": 1e308, "Y": 1e308}},
        {"p1": 1.0, "p1_emission_model": {"X": 1e308, "L": 1e308}},
        {"p2": 1.0, "p2_pauli_model": {"IX": 1e308, "ZZ": 1e308}},
        {"p2": 1.0, "p2_emission_model": {"IX": 1e308, "LL": 1e308}},
        {"idle_after_2q_linear_axes": {"X": -0.1, "Z": 1.1}},
        {"idle_after_2q_linear_axes": {"X": 0.5, "Z": 0.6}},
        {"idle_after_2q_linear_axes": {"X": 0.0}},
        {"idle_after_2q_sin2_axes": {"X": -0.1, "Z": 1.0}},
        {"idle_after_2q_sin2_axes": {"X": 0.0}},
        {"idle_after_2q_sin2_p": 1.0, "idle_after_2q_sin2_axes": {"X": 1.5e308}},
        {"idle_after_2q_sin2_p": 0.5, "idle_after_2q_sin2_axes": {"X": 1e308, "Y": 1e308}},
        {"meas_crosstalk_model": {"0->0": -0.1, "0->1": 1.1}},
        {"meas_crosstalk_model": {"0->0": 0.5, "0->1": 0.4}},
        {"meas_crosstalk_model": {"0->0": 0.0}},
        {"max_2q_per_round": 0},
        {"max_2q_per_round": -1},
        {"max_2q_per_round": 1.5},
        {"max_2q_per_round": 1e300},
        {"max_2q_per_round": 2**64},
        {"angle_power": -1.0},
        {"p2": 0.1, "angle_a": 15.0, "angle_b": 0.1},
        {"p2": 0.1, "angle_a": -5.0},
    ],
    ids=range(37),
)
def test_bad_weights_scales_and_angles_are_rejected(model):
    with pytest.raises(ValueError) as info:
        oi.Sampler(OK, json.dumps(model))
    assert str(info.value).strip()


@pytest.mark.parametrize(
    "model",
    [
        {"p1": 0.0, "p2": 0.0},
        {"p1": 1.0, "p2": 1.0, "p_meas_0": 1.0, "p_meas_1": 1.0, "p_prep": 1.0},
        {"p1": 0.1, "p1_emission_ratio": 0.6, "emission_scale": 2.0},  # capped at 1 after scaling
    ],
)
def test_boundary_chances_are_accepted(model):
    oi.Sampler(OK, json.dumps(model))


# ---------- huge shot counts and invalid counts/seeds ----------
def test_huge_shots_raise_instead_of_allocating_or_hanging():
    sampler = oi.Sampler(OK, M)
    for shots in (2**63, 2**64 - 1):
        for packed in (False, True):
            with pytest.raises(ValueError, match="too many shots"):
                sampler.sample(shots, 1, packed)
            with pytest.raises(ValueError, match="too many shots"):
                oi.run(OK, M, shots, 1)
            with pytest.raises(ValueError, match="too many shots"):
                oi.run_packed(OK, M, shots, 1)
    with pytest.raises(OverflowError):
        sampler.sample(2**64, 1)
    with pytest.raises(OverflowError):
        sampler.sample(1, 2**64)
    with pytest.raises(OverflowError):
        sampler.sample(-1, 1)
    with pytest.raises(OverflowError):
        sampler.sample(1, -1)
    for function in (oi.exact_fraction, oi.route, oi.replay_check):
        for shots in (0, 2**62, 2**63):
            with pytest.raises(ValueError):
                function(OK, M, shots, 1)


# ---------- unknown keys ----------
@pytest.mark.parametrize(
    "key",
    [
        "p1_typo",
        "nope",
        "P1",
        "p_meas_2",
        "p2_pauli_modl",
        "exact_emission_shot",
        "XTALK",
        "_mutant",
        "p1_emission_ration",
        "__proto__",
    ],
)
def test_unknown_top_level_noise_key_is_rejected(key):
    with pytest.raises(ValueError, match="unknown|mutant"):
        oi.Sampler(OK, json.dumps({key: 0.1}))


@pytest.mark.parametrize(
    "model",
    [
        {"p1_pauli_model": {"X": 1, "Q": 2}},
        {"p1_pauli_model": {"XX": 1}},
        {"p1_emission_model": {"X": 1, "Q": 2}},
        {"p1_emission_model": {"LL": 1}},
        {"p2_pauli_model": {"IX": 1, "QQ": 2}},
        {"p2_pauli_model": {"II": 1}},
        {"p2_pauli_model": {"LI": 1, "IX": 1}},
        {"p2_emission_model": {"XX": 1, "QQ": 2}},
        {"idle_after_2q_linear_axes": {"X": 1, "Q": 0}},
        {"idle_after_2q_sin2_axes": {"X": 1, "W": 0}},
        {"meas_crosstalk_model": {"0->0": 1, "0->Q": 0}},
        {"meas_crosstalk_batch": "bogus"},
        {"meas_crosstalk_prepared": "bogus"},
        {"noiseless_gate": ["h", "t"]},
        {"noiseless_gate": "h"},
    ],
    ids=range(15),
)
def test_unknown_nested_noise_key_or_bad_value_is_rejected(model):
    with pytest.raises(ValueError) as info:
        oi.Sampler(OK, json.dumps(model))
    assert str(info.value).strip()


# ---------- process boundary: no crash, no hang ----------
def test_bad_inputs_do_not_crash_or_hang_in_child_process():
    script = r"""
import json
import otoquant_ion as oi
H = 'OPENQASM 2.0;qreg q[2];creg c[2];'
OK = H + 'h q[0];cx q[0],q[1];measure q->c;'
M = '{"p1":0.01}'
cases = [
    lambda: oi.Sampler(None, M),
    lambda: oi.run(OK, {}, 1, 1),
    lambda: oi.Sampler(OK + 't q[0];', M),
    lambda: oi.Sampler(OK, '{"p1":1.1}'),
    lambda: oi.Sampler(OK, '{"p1":-0.1}'),
    lambda: oi.Sampler(OK, '{"p1_typo":1}'),
    lambda: oi.Sampler(OK, M).sample(2**63, 1),
    lambda: oi.exact_fraction(OK, M, 2**63, 1),
]
for fn in cases:
    try:
        fn()
    except (ValueError, TypeError, OverflowError, MemoryError):
        pass
    else:
        raise AssertionError('bad input was accepted')
print('all rejected')
"""
    with tempfile.TemporaryDirectory(prefix="ion-bad-input-", dir=Path(__file__).resolve().parent.parent) as tmp:
        result = subprocess.run(
            [sys.executable, "-c", script],
            cwd=tmp,
            capture_output=True,
            text=True,
            timeout=60,
        )
    assert result.returncode == 0, f"STDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
    assert "all rejected" in result.stdout
