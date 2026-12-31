# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Do two sets of measurement records come from the same distribution?

compare() gives the largest two-sample |z| over every bit, every pair of bits at the given distances, and the mean
number of ones per shot, together with the number of statistics (for a Bonferroni limit).
"""

import numpy as np


def load(path, bits):
    return np.unpackbits(np.load(path), axis=1, count=bits, bitorder="little")


def z_scores(a, b):
    """Two-sample z of the share of ones, per column. A column that is constant on both sides but differs gives 99."""
    pooled = (a.sum(0, dtype=float) + b.sum(0, dtype=float)) / (len(a) + len(b))
    variance = pooled * (1 - pooled) * (1 / len(a) + 1 / len(b))
    difference = a.mean(0) - b.mean(0)
    scaled = difference / np.sqrt(np.where(variance > 0, variance, 1))
    return np.where(variance > 0, scaled, np.where(difference != 0, 99, 0))


def compare(a, b, distances=()):
    scores = [z_scores(a, b)]
    for k in sorted({1, 2, *distances}):
        if k < a.shape[1]:
            scores.append(z_scores(a[:, k:] ^ a[:, :-k], b[:, k:] ^ b[:, :-k]))
    ones_a, ones_b = a.sum(1).astype(int), b.sum(1).astype(int)
    error = np.sqrt(ones_a.var() / len(a) + ones_b.var() / len(b) + 1e-300)
    scores.append(np.array([(ones_a.mean() - ones_b.mean()) / error]))
    scores = np.concatenate(scores)
    return float(np.abs(scores).max()), len(scores)
