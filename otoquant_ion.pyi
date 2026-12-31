# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Fast simulator for trapped-ion quantum computer noise (Clifford circuits).

qasm is OpenQASM 2 text, model_json is the noise model as JSON text; see README.md for both.
Bad input raises ValueError.
"""

from typing import final

import numpy as np
from numpy.typing import NDArray

__version__: str

@final
class Sampler:
    """A circuit and a noise model, prepared once for any number of sample calls. Can be shared between threads."""

    def __new__(cls, qasm: str, model_json: str) -> Sampler: ...
    def sample(self, shots: int, seed: int, packed: bool = False) -> NDArray[np.uint8]:
        """One row per shot, one byte (0 or 1) per classical bit.

        packed=True: 8 bits per byte, least significant bit first. The same seed gives the same shots.
        """

def run(qasm: str, model_json: str, shots: int, seed: int) -> NDArray[np.uint8]:
    """Sampler(qasm, model_json).sample(shots, seed)"""

def run_packed(qasm: str, model_json: str, shots: int, seed: int) -> NDArray[np.uint8]:
    """Sampler(qasm, model_json).sample(shots, seed, packed=True)"""

def reference_bits(qasm: str) -> list[tuple[bool, bool]]:
    """(outcome, fixed by the circuit) of every measurement in a run without noise; free outcomes are set to 0."""

def exact_fraction(qasm: str, model_json: str, shots: int, seed: int) -> float:
    """Share of the shots that needed a stabilizer tableau of their own. At most 10,000,000 shots."""

def route(qasm: str, model_json: str, shots: int, seed: int) -> tuple[bool, int, int, int]:
    """(certified, shots covered by the shared reference, shots with a new reference, shots in a tableau). At most 10,000,000 shots."""

def replay_check(qasm: str, model_json: str, shots: int, seed: int, spoil: bool = False) -> tuple[int, int, int]:
    """Rebuild shots one by one in a tableau with the same errors: (shots with a non-Pauli event, fixed outcomes checked, mismatches).

    Mismatches must be 0. spoil=True damages the shared reference on purpose, so that mismatches can appear. At most 10,000,000 shots.
    Every measurement needs its own classical bit.
    """
