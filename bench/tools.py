# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""The same circuit and the same noise for every tool.

make(tool, circuit, noise) returns
  sample(shots, seed)   the timed call
  to_bits(result)       its result as a bool array [shots, classical bits], not timed
  info                  version, or the method the tool chose

Noise:
  pauli   uniform depolarizing after every gate and readout flips, the same chance both ways, so every tool can express it
  leak    pauli, and each qubit of a 2-qubit gate leaks; gates on a leaked qubit are skipped, it reads 1, a reset restores it
  full    Quantinuum style: gate faults split into Paulis and emissions (gate removed, then a Pauli), unequal readout flips
"""

import json
import os
import re
from pathlib import Path

import numpy as np

CIRCUITS = Path(__file__).resolve().parent / "circuits"
THREADS = int(os.environ.get("RACE_THREADS", "1"))
P1, P2 = 1e-4, 1e-3  # chance of a fault per 1- and 2-qubit gate
FLIP = 1e-3  # readout flip, both ways
LEAK = 4e-4  # per qubit of a 2-qubit gate

MODELS = {
    "pauli": dict(p1=P1, p2=P2, p1_emission_ratio=0.0, p2_emission_ratio=0.0, p_meas_0=FLIP, p_meas_1=FLIP),
    "full": dict(p1=2.7e-5, p2=1.93e-3, p1_emission_ratio=0.3, p2_emission_ratio=0.38, p_meas_0=9e-4, p_meas_1=2.2e-3),
}
MODELS["leak"] = dict(MODELS["pauli"], idle_after_2q_linear_p=LEAK, idle_after_2q_linear_axes={"L": 1.0})


def load(circuit):
    """(number of qubits, operations, classical bit of each measurement)"""
    data = json.loads((CIRCUITS / f"{circuit}.json").read_text(encoding="utf-8"))
    return data["nq"], data["ops"], data["cbits"]


def load_qasm(circuit):
    return (CIRCUITS / f"{circuit}.qasm").read_text(encoding="utf-8")


def unpack(packed, count):
    return np.unpackbits(np.asarray(packed), axis=1, count=count, bitorder="little").astype(bool)


def by_classical_bit(bits, cbits):
    """Columns in the order of the measurements -> columns in the order of the classical bits."""
    ordered = np.empty_like(bits)
    ordered[:, cbits] = bits
    return ordered


def stim_text(ops, noise, readout_noise):
    """The noisy circuit in Stim's language. readout_noise: write Clifft's READOUT_NOISE; otherwise the caller adds flips."""
    lines = []
    for gate, qubits in ops:
        targets = " ".join(map(str, qubits))
        if gate == "M":
            lines.append("M " + targets)
            if readout_noise:
                lines.append(f"READOUT_NOISE({FLIP},{FLIP}) rec[-1]")
        elif gate == "R":
            lines.append("R " + targets)
        else:
            if gate == "ZZ":
                lines += [f"Z {qubits[0]}", f"Z {qubits[1]}"]
            elif gate:
                lines.append(f"{gate} {targets}")
            if len(qubits) == 1:
                lines.append(f"DEPOLARIZE1({P1}) {targets}")
            else:
                lines.append(f"DEPOLARIZE2({P2}) {targets}")
                if noise == "leak":
                    lines += [f"LEAKAGE({LEAK}) {q}" for q in qubits]
    return "\n".join(lines) + "\n"


def make_ion(tool, circuit, noise):
    import otoquant_ion

    sampler = otoquant_ion.Sampler(load_qasm(circuit), json.dumps(MODELS[noise]))
    count = len(load(circuit)[2])
    if tool == "q":
        return lambda shots, seed: sampler.sample(shots, seed, True), lambda r: unpack(r, count), otoquant_ion.__file__
    return lambda shots, seed: sampler.sample(shots, seed), lambda r: np.asarray(r).astype(bool), otoquant_ion.__file__


def stim_circuit(circuit, noise):
    import stim

    text = re.sub(r"(?m)^M (\d+)$", rf"M({FLIP}) \1", stim_text(load(circuit)[1], noise, readout_noise=False))
    if noise == "leak":  # Ellis's words: a leak is a loss, a reset brings the qubit back
        text = re.sub(r"(?m)^LEAKAGE\(", "I_ERROR[loss](", text)
        text = re.sub(r"(?m)^R (\d+)$", r"I_ERROR[reload] \1\nR \1", text)
    return stim.Circuit(text)


def make_stim(tool, circuit, noise):
    import stim

    if noise == "leak":
        raise ValueError("Stim has no leakage")
    cbits = load(circuit)[2]
    sampler = stim_circuit(circuit, noise).compile_sampler(seed=1)
    return (
        lambda shots, seed: sampler.sample(shots, bit_packed=True),
        lambda r: by_classical_bit(unpack(r, len(cbits)), cbits),
        stim.__version__,
    )


def make_ellis(tool, circuit, noise):
    import ellis

    cbits = load(circuit)[2]
    options = dict(readout=ellis.Readout(lost=(0.0, 1.0, 0.0))) if noise == "leak" else {}  # a lost qubit reads 1
    sampler = ellis.compile_sampler(stim_circuit(circuit, noise), seed=1, **options)
    return (
        lambda shots, seed: sampler.sample(shots, bit_packed=True, threads=THREADS),
        lambda r: by_classical_bit(unpack(r.measurements, len(cbits)), cbits),
        f"{sampler.method}: {sampler.reason}",
    )


def make_clifft(tool, circuit, noise):
    import clifft

    _, ops, cbits = load(circuit)
    if noise == "pauli":
        program = clifft.compile(stim_text(ops, noise, readout_noise=True))
        options = dict(threads=THREADS, keep_records="measurements", bit_packed=True)
        return (
            lambda shots, seed: clifft.sample(program, shots, seed=seed, **options),
            lambda r: by_classical_bit(unpack(getattr(r, "measurements", r), len(cbits)), cbits),
            clifft.__version__,
        )
    from clifft import noncomp

    # chance to read 0 and 1 in each state of the qubit; the last one is the leaked state, which reads 1
    readout = [[1 - FLIP, FLIP, FLIP, FLIP, 1.0], [FLIP, 1 - FLIP, 1 - FLIP, 1 - FLIP, 0.0]]
    model = noncomp.Model(classifier=noncomp.Classifier(readout))
    program = noncomp.compile(stim_text(ops, noise, readout_noise=False), model, execution="auto")
    return (
        lambda shots, seed: program.sample(shots, seed=seed, threads=THREADS),
        lambda r: by_classical_bit(np.asarray(r.measurements).astype(bool), cbits),
        f"{clifft.__version__} {program.strategy}",
    )


def add_qliff_gate(target, gate, qubits):
    """qliff has no native ZZ or sqrt(Y): they are written with its own gates, without extra noise."""
    if not gate:  # only the noise of this place in the circuit
        return
    if gate == "ZZ":
        target.Z(qubits[0])
        target.Z(qubits[1])
    elif gate.startswith("SQRT_ZZ"):
        target.CX(*qubits)
        getattr(target, "S" + gate.removeprefix("SQRT_ZZ"))(qubits[1])
        target.CX(*qubits)
    else:
        replacement = {"SQRT_X": ["SX"], "SQRT_X_DAG": ["SX_DAG"], "SQRT_Y": ["H", "X"], "SQRT_Y_DAG": ["H", "Z"]}
        for name in replacement.get(gate, [gate]):
            getattr(target, name)(*qubits)


def make_qliff(tool, circuit, noise):
    """qliff: packed records, its native form. qliff_u8: one byte per bit."""
    import qliff
    from qliff.noise import Leakage, Readout

    count, ops, cbits = load(circuit)
    if noise == "full" or (noise == "leak" and any(gate.startswith(("SQRT_ZZ", "ZZ")) for gate, _ in ops)):
        raise ValueError("qliff cannot express this row")
    target = qliff.Circuit(count)
    for gate, qubits in ops:
        if gate in ("M", "R"):
            getattr(target, gate)(*qubits)
            continue
        add_qliff_gate(target, gate, qubits)
        if len(qubits) == 1:
            target.DEPOLARIZE1(qubits, P1)
        else:
            target.DEPOLARIZE2(qubits, P2)
    readout = Readout(FLIP, FLIP)
    noisy = target.noise(readout + Leakage(blind=LEAK, read1=1.0) if noise == "leak" else readout)

    def run(shots, seed):
        return noisy.sample(shots, seed=seed, records=True, device="cpu")

    if tool == "qliff":
        return (
            lambda shots, seed: run(shots, seed).packed("records"),
            lambda r: by_classical_bit(unpack(r, len(cbits)), cbits),
            qliff.__version__,
        )
    return (
        lambda shots, seed: run(shots, seed).records,
        lambda r: by_classical_bit(np.asarray(r).astype(bool), cbits),
        qliff.__version__,
    )


def make_pecos(tool, circuit, noise):
    """pecos_<engine>_build: built once. pecos_<engine>_fresh: built before every call, not timed."""
    import pecos

    if noise == "leak":
        raise ValueError("leakage is not raced against PECOS")
    engine, pattern = tool.removeprefix("pecos_").rsplit("_", 1)
    model = MODELS[noise]
    count = len(load(circuit)[2])
    text = re.sub(r"(?m)^\s*include.*$", "", load_qasm(circuit))
    text = text.replace("OPENQASM 2.0;", 'OPENQASM 2.0;\ninclude "hqslib1.inc";', 1)
    text = text.replace("rzz(pi/2)", "szz")  # PECOS's own native ZZ(pi/2), one gate

    def simulation(seed):
        builder = pecos.GeneralNoiseModelBuilder()
        for name, value in model.items():
            builder = getattr(builder, "with_" + name)(value)
        quantum = getattr(pecos, engine)()
        return pecos.sim(pecos.Qasm(text)).noise(builder).seed(seed).workers(THREADS).quantum(quantum)

    def to_bits(result):
        return np.array([[(int(shot) >> i) & 1 for i in range(count)] for shot in result.to_dict()["c"]], bool)

    if pattern == "build":
        built = simulation(3).build()
        return lambda shots, seed: built.run(shots), to_bits, engine

    ready = [simulation(3)]

    def sample(shots, seed):
        return ready[0].run(shots)

    def prepare(seed):
        ready[0] = simulation(seed)

    sample.prep = prepare
    return sample, to_bits, engine


MAKERS = {
    "q": make_ion,
    "q_u8": make_ion,
    "stim": make_stim,
    "ellis": make_ellis,
    "clifft": make_clifft,
    "qliff": make_qliff,
    "qliff_u8": make_qliff,
}


def make(tool, circuit, noise):
    maker = make_pecos if tool.startswith("pecos_") else MAKERS[tool]
    return maker(tool, circuit, noise)
