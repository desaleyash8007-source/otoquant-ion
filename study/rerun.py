"""Sample chunk 0 of all ten distance-3 cells again with the installed otoquant_ion and compare the counts.

Same seed (1000), same shots (1e6), so the counts must be identical. Needs stim, pymatching and numpy.
Writes nothing.
"""

import json
import os
import pathlib
import sys

os.environ.setdefault("RAYON_NUM_THREADS", "4")
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy
import pymatching
import stim
import otoquant_ion as oi
from common import ARMS, circuit, proxy_graph_circuit, to_qasm


def main():
    print(
        "python %s, numpy %s, stim %s, pymatching %s, otoquant_ion %s"
        % (sys.version.split()[0], numpy.__version__, stim.__version__, pymatching.__version__, oi.__version__)
    )
    different = 0
    for basis in "zx":
        for arm, (noise, lru) in ARMS.items():
            with open(HERE / "results-hp" / ("d3_%s_%s.jsonl" % (basis, arm))) as f:
                first = json.loads(f.readline())
            assert first["chunk"] == 0
            c = circuit(3, basis, lru)
            rec = oi.Sampler(to_qasm(c), json.dumps(noise)).sample(first["shots"], seed=1000, packed=True)
            det, obs = c.compile_m2d_converter().convert(measurements=rec, separate_observables=True, bit_packed=True)
            mt = pymatching.Matching.from_detector_error_model(
                proxy_graph_circuit(c).detector_error_model(decompose_errors=True)
            )
            errors = int((mt.decode_batch(det, bit_packed_shots=True)[:, 0] != (obs[:, 0] & 1)).sum())
            different += errors != first["errors"]
            print(
                "d3 %s %-15s recorded %5d now %5d %s"
                % (basis, arm, first["errors"], errors, "identical" if errors == first["errors"] else "DIFFERENT"),
                flush=True,
            )
    print("%d of 10 cells different" % different)
    return 1 if different else 0


if __name__ == "__main__":
    raise SystemExit(main())
