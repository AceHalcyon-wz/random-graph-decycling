#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Search exact linear identities among terminal cell counts across buckets."""
import random
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2465.tau_engine import tau_A  # noqa: E402

KEYS = [("n", "e"), ("e", "n"), ("c", "c"), ("n", "c"), ("c", "n"),
        ("a", "b"), ("b", "a"), ("a", "c"), ("c", "a"), ("b", "c"), ("c", "b")]


def main():
    rows = []
    labels = []
    rng = random.Random(246622)
    for n in range(4, 8):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for it in range(40):
            E = rng.sample(pairs, rng.randint(n, min(n + 3, len(pairs))))
            terms = tuple(rng.sample(range(n), 3))
            N, tau, _ = tau_A(n, E, terms)
            if sum(N.values()) == 0:
                continue
            rows.append([N[k] for k in KEYS])
            labels.append((n, E, terms, tau))
    X = np.array(rows, dtype=float)
    print("shape", X.shape)
    # SVD nullspace of cell-count matrix: identities valid across all sampled buckets.
    u, s, vh = np.linalg.svd(X, full_matrices=False)
    print("singular values", np.round(s, 6))
    for i, sv in enumerate(s):
        if sv < 1e-7:
            print("null vector", dict(zip(KEYS, np.round(vh[i], 8))))
    # Check candidate N_ne <= positive combos; report minimum slack for simple weights.
    candidates = {
        "cc": np.array([0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0]),
        "nc+cn": np.array([0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0]),
        "ab+ba": np.array([0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0]),
        "ac+ca+bc+cb": np.array([0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1]),
    }
    for name, w in candidates.items():
        slack = X @ w - X[:, 0] - X[:, 1]
        print(name, "min slack", slack.min(), "negative rows", int((slack < -1e-9).sum()))
    # Least squares fit ne+en ~ positive cells, nonnegative coefficients.
    from scipy.optimize import lsq_linear
    y = X[:, 0] + X[:, 1]
    A = X[:, 2:]
    res = lsq_linear(A, y, bounds=(0, np.inf))
    print("NNLS coefficients", dict(zip(KEYS[2:], np.round(res.x, 6))),
          "max residual", np.abs(A @ res.x - y).max())


if __name__ == "__main__":
    main()
