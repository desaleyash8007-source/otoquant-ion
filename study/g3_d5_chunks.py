"""G3, distance 5, PECOS side, in small pieces (ADDENDUM-2). Resumable: finished pieces are skipped."""
import os, sys, time, pymatching
from common import *
from g3 import records

CHUNK, PIECES, OUT = 25_000, 40, "g3pecos_d5_chunks.txt"
workers = int(sys.argv[1])
pieces = int(sys.argv[2]) if len(sys.argv) > 2 else PIECES
done = set()
if os.path.exists(OUT):
    done = {tuple(l.split()[2:5]) for l in open(OUT) if l.startswith("pecos d5")}
cells = []
for b, basis in enumerate("zx"):
    for a, arm in enumerate(("full", "full_lru")):
        noise, lru = ARMS[arm]
        c = circuit(5, basis, lru)
        mt = pymatching.Matching.from_detector_error_model(proxy_graph_circuit(c).detector_error_model(decompose_errors=True))
        cells.append((basis, arm, noise, c, mt, 505_000 + 1000 * (2 * b + a)))
for k in range(pieces):
    for basis, arm, noise, c, mt, base in cells:
        if (basis, arm, str(k)) in done:
            continue
        t = time.perf_counter()
        rec = records(to_qasm(c), c.num_measurements, noise, CHUNK, base + k, workers)
        det, obs = c.compile_m2d_converter().convert(measurements=rec, separate_observables=True)
        e = int((mt.decode_batch(det)[:, 0] != obs[:, 0]).sum())
        with open(OUT, "a") as f:
            f.write("pecos d5 %s %s %d seed %d errors %d shots %d firedsum %d dets %d secs %.0f\n"
                    % (basis, arm, k, base + k, e, CHUNK, int(det.sum()), det.shape[1], time.perf_counter() - t))
