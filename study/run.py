"""Main run, rules in PREREG.md. One process per cell, one thread each; appends one line per chunk, resumable."""
import json, os, sys
os.environ["RAYON_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np, pymatching, otoquant_ion as oi
from multiprocessing import Pool
from common import *
CHUNK, MAX_SHOTS, MIN_ERR = 1_000_000, 50_000_000, 200
os.makedirs("results", exist_ok=True)

def cell(key):
    d, basis, arm = key
    noise, lru = ARMS[arm]
    c = circuit(d, basis, lru); conv = c.compile_m2d_converter(); s = oi.Sampler(to_qasm(c), json.dumps(noise))
    mt = pymatching.Matching.from_detector_error_model(proxy_graph_circuit(c).detector_error_model(decompose_errors=True))
    # packed and unpacked paths must give the same shots
    a, b = s.sample(1000, seed=7).astype(bool), s.sample(1000, seed=7, packed=True)
    assert (np.packbits(a, axis=1, bitorder="little") == b).all(), "packed bit order"
    OUT = "results/d%d_%s_%s.jsonl" % key        # one file per cell, one writer
    done = [json.loads(x) for x in open(OUT) if x.endswith("}\n")] if os.path.exists(OUT) else []
    assert [r["chunk"] for r in done] == list(range(len(done))), "broken file " + OUT
    k, errs = len(done), sum(r["errors"] for r in done)
    while errs < MIN_ERR and k * CHUNK < MAX_SHOTS:
        rec = s.sample(CHUNK, seed=1000 + k, packed=True)
        det, obs = conv.convert(measurements=rec, separate_observables=True, bit_packed=True)
        del rec
        pred = mt.decode_batch(det, bit_packed_shots=True)
        e = int((pred[:, 0] != (obs[:, 0] & 1)).sum())
        errs += e
        with open(OUT, "a") as f:
            f.write(json.dumps(dict(d=d, basis=basis, arm=arm, chunk=k, shots=CHUNK, errors=e)) + "\n")
        k += 1
    print("done", key, "shots", k * CHUNK, "errors", errs, flush=True)

if __name__ == "__main__":
    cells = [(d, b, a) for d in (3, 5, 7, 9, 11) for a in ARMS for b in "zx"]
    with Pool(int(sys.argv[1]), maxtasksperchild=1) as p:
        for _ in p.imap_unordered(cell, cells):
            pass
    print("ALL DONE")
