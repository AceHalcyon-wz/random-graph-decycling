#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""LP audit of the half-on-S,T fractional cover and complementary slackness."""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import max_pf_sets  # noqa: E402
from research.r2466.beta_packing import witness_masks  # noqa: E402


def lp_tau(n, ws):
    A = np.zeros((len(ws), n))
    for i, w in enumerate(ws):
        r = w
        while r:
            b = r & -r
            A[i, b.bit_length() - 1] = 1
            r ^= b
    res = linprog(np.ones(n), A_ub=-A, b_ub=-np.ones(len(ws)),
                  bounds=(0, None), method="highs")
    return res.fun, res.x


def main():
    # K4 shared d=3: S=0,1,2 T=3,4,5, C empty
    edges = [(i, j) for i in range(3) for j in range(i + 1, 3)]
    edges += [(i, j) for i in range(3, 6) for j in range(i + 1, 6)]
    edges += [(i, j) for i in range(3) for j in range(3, 6)]
    n = 6
    ws = witness_masks(n, edges)
    tau, x = lp_tau(n, ws)
    print("K4 d3 tau*", tau, "x", np.round(x, 4))

    # two disjoint K4s, no cross edges: two min covers are not disjoint unique
    edges = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    edges += [(4 + i, 4 + j) for i in range(4) for j in range(i + 1, 4)]
    ws = witness_masks(8, edges)
    tau, x = lp_tau(8, ws)
    print("2K4 tau*", tau, "x", np.round(x, 4))


if __name__ == "__main__":
    main()
