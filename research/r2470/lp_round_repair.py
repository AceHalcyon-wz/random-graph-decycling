#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Round ownership LP, repair overfull components, and greedily add vertices back."""
import heapq
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x  # noqa: E402


def components(n, adj, selected):
    seen = [False] * n
    comps = []
    for s in range(n):
        if not selected[s] or seen[s]:
            continue
        stack = [s]; seen[s] = True; vs = []
        while stack:
            x = stack.pop(); vs.append(x)
            for y in adj[x]:
                if selected[y] and not seen[y]:
                    seen[y] = True; stack.append(y)
        e = sum(len(adj[x]) for x in vs) // 2
        comps.append((vs, e))
    return comps


def repair(n, edges, selected, max_steps=10000):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b); adj[b].append(a)
    selected = selected.copy()
    removed = []
    steps = 0
    while True:
        comps = components(n, adj, selected)
        bad = [(vs, e) for vs, e in comps if e > len(vs)]
        if not bad:
            break
        # Repair the component with largest excess; remove a vertex maximizing
        # incident internal edges per unit, tie by LP fraction / id.
        vs, e = max(bad, key=lambda z: z[1] - len(z[0]))
        vset = set(vs)
        best = max(vs, key=lambda v: (sum(1 for w in adj[v] if w in vset), len(adj[v]), -v))
        selected[best] = False
        removed.append(best)
        steps += 1
        if steps > max_steps:
            raise RuntimeError("too many repairs")
    # Add back removed vertices in increasing internal degree if feasibility test passes.
    # Recompute component excess locally by full scan after each accepted candidate;
    # only a small number of add-backs is expected.
    changed = True
    while changed:
        changed = False
        for v in removed[:]:
            selected[v] = True
            comps = components(n, adj, selected)
            if all(e <= len(vs) for vs, e in comps):
                removed.remove(v)
                changed = True
            else:
                selected[v] = False
    comps = components(n, adj, selected)
    assert all(e <= len(vs) for vs, e in comps)
    return selected, removed


def run(n, seed=24702):
    rng = np.random.default_rng(seed + n)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    mask = rng.random(len(pairs)) < 3.0 / n
    edges = [pairs[i] for i in np.flatnonzero(mask)]
    u = np.array([a for a, b in edges]); v = np.array([b for a, b in edges])
    t0 = time.time()
    lp, x = ownership_x(n, u, v)
    for thresh in (0.5, 0.4, 0.6):
        selected = x >= thresh
        k0 = int(selected.sum())
        sel, rem = repair(n, edges, selected)
        print("n", n, "thr", thresh, "LP", lp, "LP/n", lp / n,
              "roundK", k0, "repair_removed", len(rem), "K", int(sel.sum()),
              "E0/n", 1 - sel.sum() / n, "gap_to_theta",
              (n - sel.sum()) / n - 0.13480,
              "sec", round(time.time() - t0, 1), flush=True)


if __name__ == "__main__":
    for n in (800, 1600, 3200):
        run(n)
