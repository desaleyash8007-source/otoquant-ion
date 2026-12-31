# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""One measurement in a fresh process: worker.py MODE TOOL CIRCUIT NOISE SEED OUT SHOTS_OR_SECONDS

MODE bits   sample SHOTS shots and save the records to OUT (packed, .npy)
MODE time   set-up (reported apart), warm-up, probe, then calls of a fixed size until SECONDS of call time; JSON to OUT

Environment: RACE_THREADS (default 1); RACE_PIN=1 with RACE_CPU_MASK holds the process on those logical processors (Windows).
The last line printed is the result as JSON.
"""

import ctypes
import json
import os
import sys
import time
import traceback

THREADS = os.environ.get("RACE_THREADS", "1")
for variable in ("RAYON_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = THREADS  # read by the libraries when they are imported

import numpy as np  # noqa: E402

import tools  # noqa: E402

ABOVE_NORMAL_PRIORITY_CLASS = 0x8000
MAX_SHOTS_PER_CALL = 8_000_000


def pin():
    """Hold a one-thread run on the processors of RACE_CPU_MASK, at above-normal priority."""
    mask = int(os.environ.get("RACE_CPU_MASK", "0"), 0)
    if not mask or os.environ.get("RACE_PIN") != "1" or os.name != "nt":
        return
    kernel32 = ctypes.windll.kernel32
    kernel32.GetCurrentProcess.restype = ctypes.c_void_p
    kernel32.SetProcessAffinityMask.argtypes = [ctypes.c_void_p, ctypes.c_size_t]
    kernel32.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_ulong]
    if not kernel32.SetProcessAffinityMask(kernel32.GetCurrentProcess(), mask):
        raise OSError("cannot hold the process on processors %#x" % mask)
    kernel32.SetPriorityClass(kernel32.GetCurrentProcess(), ABOVE_NORMAL_PRIORITY_CLASS)


def save_records(call, to_bits, shots, seed, out):
    records, seconds = call(shots, seed)
    bits = to_bits(records)
    assert len(bits) == shots
    np.save(out, np.packbits(bits, axis=1, bitorder="little"))
    return dict(shots=shots, s=seconds, ones=float(bits.mean()))


def measure_rate(call, tool, circuit, noise, seconds, seed):
    call(16, seed)  # warm-up
    shots = 16
    while True:  # probe: grow until one call takes 0.05 s
        _, elapsed = call(shots, seed + 1)
        if elapsed >= 0.05 or shots >= 1 << 20:
            break
        shots *= 4
    fixed = min(call(16, seed + 1)[1] for _ in range(2))
    if shots > 16:  # keep the fixed cost of a call out of the estimate
        elapsed = max(elapsed - fixed, elapsed * 0.02)

    # at most 250 MB of output per call, one byte or one bit per readout
    bits = len(tools.load(circuit)[2])
    one_byte_per_bit = tool in ("q_u8", "qliff_u8") or (noise == "leak" and tool not in ("q", "qliff", "ellis"))
    limit = int((2.5e8 if one_byte_per_bit else 2e9) / bits)
    size = int(max(16, min(shots / elapsed * seconds / 8, limit, MAX_SHOTS_PER_CALL)))

    total_time = total_shots = calls = 0
    while total_time < seconds:
        records, elapsed = call(size, seed + 2 + calls)
        calls += 1
        total_time += elapsed
        total_shots += size
        del records  # released before the next call, as a batch user would
    return dict(
        call_16_shots_s=fixed, M=size, calls=calls, shots=total_shots, s=total_time, rate=total_shots / total_time
    )


def main(argv):
    mode, tool, circuit, noise, seed, out, amount = argv
    result = dict(threads=THREADS, tool=tool, circuit=circuit, noise=noise, seed=int(seed))
    pin()
    try:
        start = time.perf_counter()
        sample, to_bits, info = tools.make(tool, circuit, noise)
        result.update(setup_s=time.perf_counter() - start, info=str(info))
        prepare = getattr(sample, "prep", lambda seed: None)

        def call(shots, seed):
            prepare(seed)
            start = time.perf_counter()
            records = sample(shots, seed)
            return records, time.perf_counter() - start

        if mode == "bits":
            result.update(save_records(call, to_bits, int(amount), int(seed), out))
        else:
            result.update(measure_rate(call, tool, circuit, noise, float(amount), int(seed)))
    except Exception:  # a tool that fails is a result too: race.py reports it
        result["error"] = traceback.format_exc()[-1500:]
    if mode == "time":
        with open(out, "w") as f:
            json.dump(result, f)
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
