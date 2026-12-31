import json, numpy as np, pymatching, otoquant_ion as oi
from common import *
for d in (3, 5):
    for basis in "zx":
        for arm in ("full", "full_lru"):
            noise, lru = ARMS[arm]
            c = circuit(d, basis, lru); n = 1_000_000
            rec = oi.Sampler(to_qasm(c), json.dumps(noise)).sample(n, seed=21 + d).astype(bool)
            det, obs = c.compile_m2d_converter().convert(measurements=rec, separate_observables=True)
            mt = pymatching.Matching.from_detector_error_model(proxy_graph_circuit(c).detector_error_model(decompose_errors=True))
            e = int((mt.decode_batch(det)[:, 0] != obs[:, 0]).sum())
            print("ours  d%d %s %s errors %d shots %d fired %.5f" % (d, basis, arm, e, n, det.mean()), flush=True)
