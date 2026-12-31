import sys, time, numpy as np, pymatching
from common import *

def records(qasm, nm_bits, noise, n, seed, workers):
    text = qasm.replace("OPENQASM 2.0;", 'OPENQASM 2.0;\ninclude "hqslib1.inc";', 1)
    import pecos
    from pecos import sim, Qasm, GeneralNoiseModelBuilder as G
    unit = lambda m: {k: v / sum(m.values()) for k, v in m.items()}   # PECOS wants weights that sum to 1
    nm = (G().with_p1(noise["p1"]).with_p2(noise["p2"])
          .with_p1_emission_ratio(noise["p1_emission_ratio"]).with_p2_emission_ratio(noise["p2_emission_ratio"])
          .with_p1_emission_model(unit(noise["p1_emission_model"])).with_p2_emission_model(unit(noise["p2_emission_model"]))
          .with_p_meas_0(noise["p_meas_0"]).with_p_meas_1(noise["p_meas_1"])
          .with_leakage_scale(0.0 if noise.get("leak2depolar") else 1.0).with_p_prep(0.0).with_seepage_prob(0.0).with_p_meas_crosstalk(0.0).with_p_prep_crosstalk(0.0)
          .with_p_idle_linear(noise["idle_after_2q_linear_p"], noise["idle_after_2q_linear_axes"]).with_idle_after_2q(1.0))
    v = sim(Qasm(text)).noise(nm).seed(seed).workers(workers).quantum(pecos.sparse_stab()).run(n).to_dict()["c"]
    raw = b"".join(int(x).to_bytes((nm_bits + 7) // 8, "little") for x in v)
    return np.unpackbits(np.frombuffer(raw, np.uint8).reshape(len(v), -1), axis=1, count=nm_bits, bitorder="little").astype(bool)

if __name__ == "__main__":
    side, n = sys.argv[1], 1_000_000
    for basis in "zx":
        for arm in ("leak_as_depol", "gate_leak_only", "pauli_only"):
            noise, lru = ARMS[arm]
            c = circuit(3, basis, lru)
            if side == "pecos":
                rec = records(to_qasm(c), c.num_measurements, noise, n, 900, 12)
            else:
                import json, otoquant_ion as oi
                rec = oi.Sampler(to_qasm(c), json.dumps(noise)).sample(n, seed=31).astype(bool)
            det, obs = c.compile_m2d_converter().convert(measurements=rec, separate_observables=True)
            mt = pymatching.Matching.from_detector_error_model(proxy_graph_circuit(c).detector_error_model(decompose_errors=True))
            e = int((mt.decode_batch(det)[:, 0] != obs[:, 0]).sum())
            print("%s d3 %s %s errors %d shots %d fired %.5f" % (side, basis, arm, e, n, det.mean()), flush=True)
