#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Same-instance LP upper value vs mature feasible forest/pseudoforest deletion."""
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x  # noqa: E402
from decycling.statphys.sa import greedy_fvs, sa_fvs, verify_fvs  # noqa: E402


def adj_from(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b); adj[b].append(a)
    return adj


def main():
    for n in (800, 1600):
        rng = np.random.default_rng(24702 + n)
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        mask = rng.random(len(pairs)) < 3.0 / n
        edges = [pairs[i] for i in np.flatnonzero(mask)]
        u = np.array([a for a, b in edges]); v = np.array([b for a, b in edges])
        lp, x = ownership_x(n, u, v)
        adj = adj_from(n, edges)
        S0 = greedy_fvs(adj, n)
        print("n", n, "LP", lp, "LP/n", lp / n, "greedy FVS", len(S0),
              "Kforest", n - len(S0), "LP-Kf", lp - (n - len(S0)), flush=True)
        best = len(S0)
        for seed in range(2):
            t0 = time.time()
            S = sa_fvs(adj, n, S0, seed=seed, sweeps=120)
            assert verify_fvs(adj, n, S)
            best = min(best, len(S))
            print(" SA", seed, "FVS", len(S), "best", best,
                  "LP-Kf_best", lp - (n - best), "sec", round(time.time() - t0, 1),
                  flush=True)


if __name__ == "__main__":
    main()
