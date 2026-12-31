import sys, time, numpy as np, pymatching
import pecos
from pecos import sim, Qasm, GeneralNoiseModelBuilder as G
from common import *

def records(qasm, nm_bits, noise, n, seed, workers):
    text = qasm.replace("OPENQASM 2.0;", 'OPENQASM 2.0;\ninclude "hqslib1.inc";', 1)
    unit = lambda m: {k: v / sum(m.values()) for k, v in m.items()}   # PECOS wants weights that sum to 1
    nm = (G().with_p1(noise["p1"]).with_p2(noise["p2"])
          .with_p1_emission_ratio(noise["p1_emission_ratio"]).with_p2_emission_ratio(noise["p2_emission_ratio"])
          .with_p1_emission_model(unit(noise["p1_emission_model"])).with_p2_emission_model(unit(noise["p2_emission_model"]))
          .with_p_meas_0(noise["p_meas_0"]).with_p_meas_1(noise["p_meas_1"])
          .with_p_prep(0.0).with_seepage_prob(0.0).with_p_meas_crosstalk(0.0).with_p_prep_crosstalk(0.0)
          .with_p_idle_linear(noise["idle_after_2q_linear_p"], noise["idle_after_2q_linear_axes"]).with_idle_after_2q(1.0))
    v = sim(Qasm(text)).noise(nm).seed(seed).workers(workers).quantum(pecos.sparse_stab()).run(n).to_dict()["c"]
    raw = b"".join(int(x).to_bytes((nm_bits + 7) // 8, "little") for x in v)
    return np.unpackbits(np.frombuffer(raw, np.uint8).reshape(len(v), -1), axis=1, count=nm_bits, bitorder="little").astype(bool)

if __name__ == "__main__":
    n, workers = int(sys.argv[1]), int(sys.argv[2])
    for d in (3, 5):
        for basis in "zx":
            for arm in ("full", "full_lru"):
                noise, lru = ARMS[arm]
                c = circuit(d, basis, lru)
                t = time.perf_counter()
                rec = records(to_qasm(c), c.num_measurements, noise, n, 500 + d, workers)
                det, obs = c.compile_m2d_converter().convert(measurements=rec, separate_observables=True)
                mt = pymatching.Matching.from_detector_error_model(proxy_graph_circuit(c).detector_error_model(decompose_errors=True))
                e = int((mt.decode_batch(det)[:, 0] != obs[:, 0]).sum())
                print("pecos d%d %s %s errors %d shots %d fired %.5f secs %.0f" % (d, basis, arm, e, n, det.mean(), time.perf_counter() - t), flush=True)
