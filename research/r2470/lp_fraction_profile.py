#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Large-n ownership LP fractional profile and floor-set feasibility."""
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x  # noqa: E402
from research.r2466.hamming_entropy import pf_mask  # noqa: E402


def fast_pf(n, edges, selected):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        if (selected >> a & 1) and (selected >> b & 1):
            adj[a].append(b); adj[b].append(a)
    seen = 0
    for s in range(n):
        if not (selected >> s & 1) or (seen >> s & 1):
            continue
        stack = [s]; seen |= 1 << s
        verts = 0; deg = 0
        while stack:
            x = stack.pop(); verts += 1; deg += len(adj[x])
            for y in adj[x]:
                if not (seen >> y & 1):
                    seen |= 1 << y; stack.append(y)
        if deg // 2 > verts:
            return False
    return True


def main():
    rng = np.random.default_rng(24702)
    for n in (800, 1600, 3200):
        c = 3.0
        # G(n,c/n): uniform pairs via geometric-ish sampling for sparse n; use rng choice.
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        p = c / n
        mask = rng.random(len(pairs)) < p
        edges = np.array([pairs[i] for i in np.flatnonzero(mask)], dtype=np.int32)
        u, v = edges[:, 0], edges[:, 1]
        t0 = time.time()
        lp, x = ownership_x(n, u, v)
        frac = (x > 1e-7) & (x < 1 - 1e-7)
        ones = x > 1 - 1e-7
        zeros = x < 1e-7
        sumfrac = np.sum(x[frac]) + np.sum(1 - x[frac])  # distance to nearest binary
        # More informative: mass lost by floor and by ceil.
        floor_loss = np.sum(x[frac])
        ceil_gain = np.sum(1 - x[frac])
        print("n", n, "m", len(u), "LP", lp, "LP/n", lp / n,
              "ones", ones.sum(), "frac", frac.sum(), "zeros", zeros.sum(),
              "floor_loss", floor_loss, "ceil_gain", ceil_gain,
              "xfrac mean", x[frac].mean() if frac.any() else 0,
              "sec", round(time.time() - t0, 1), flush=True)
        # floor set feasibility via edge counts; use CSR-like adjacency.
        sel = 0
        for i in np.flatnonzero(ones):
            sel |= 1 << int(i)
        ok = fast_pf(n, edges.tolist(), sel)
        print(" floor set pf", ok, flush=True)
        # round x>=0.5 and test; repair by deleting vertices from overfull components if needed.
        sel2 = 0
        for i in np.flatnonzero(x >= 0.5):
            sel2 |= 1 << int(i)
        print(" threshold .5 pf", fast_pf(n, edges.tolist(), sel2),
              "size", (x >= 0.5).sum(), flush=True)


if __name__ == "__main__":
    main()
