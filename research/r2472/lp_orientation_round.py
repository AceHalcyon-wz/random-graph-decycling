# -*- coding: utf-8 -*-
"""Round the ownership LP through sampled edge ownership pointers."""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2472.lp_floor_extend import sample_er


def ownership_full(n, u, v):
    m = len(u); nx = n + 2 * m
    c = np.zeros(nx); c[:n] = -1.0
    rows = []; cols = []; vals = []; b = []; r = 0
    for ei in range(m):
        a = int(u[ei]); bb = int(v[ei])
        rows += [r, r, r, r]; cols += [a, bb, n + 2 * ei, n + 2 * ei + 1]
        vals += [1.0, 1.0, -1.0, -1.0]; b.append(1.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei, a]; vals += [1.0, -1.0]; b.append(0.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei + 1, bb]; vals += [1.0, -1.0]; b.append(0.0); r += 1
    for vv in range(n):
        idx = np.flatnonzero((u == vv) | (v == vv))
        rows += [r] * (1 + len(idx))
        cols += [vv] + [n + 2 * e + (1 if v[e] == vv else 0) for e in idx]
        vals += [-1.0] + [1.0] * len(idx); b.append(0.0); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nx)).tocsr()
    res = linprog(c, A_ub=A, b_ub=np.array(b), bounds=[(0, 1)] * n + [(0, None)] * (2 * m), method="highs")
    assert res.success
    return -res.fun, res.x[:n], res.x[n:].reshape(m, 2)


def greedy_cover(n, edges):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    alive = [True] * n; cover = set()
    while True:
        best = None
        for v in range(n):
            if alive[v] and adj[v]:
                d = sum(alive[w] for w in adj[v])
                if best is None or d > best[0]:
                    best = (d, v)
        if best is None or best[0] == 0:
            break
        v = best[1]; cover.add(v); alive[v] = False
        for w in list(adj[v]):
            adj[w].discard(v)
        adj[v].clear()
    return cover


def round_once(n, edges, x, y, rng):
    m = len(edges); ptr = np.full(n, -1, dtype=np.int32)
    loads = np.zeros(n)
    for ei, (a, b) in enumerate(edges):
        loads[a] += y[ei, 0]; loads[b] += y[ei, 1]
    for ei, (a, b) in enumerate(edges):
        a = int(a); b = int(b)
        den = max(1.0, loads[a])
        if ptr[a] < 0 and rng.random() < y[ei, 0] / den:
            ptr[a] = ei
        den = max(1.0, loads[b])
        if ptr[b] < 0 and rng.random() < y[ei, 1] / den:
            ptr[b] = ei
    uncovered = []
    for ei, (a, b) in enumerate(edges):
        if ptr[a] != ei and ptr[b] != ei:
            uncovered.append((int(a), int(b)))
    cover = greedy_cover(n, uncovered)
    return n - len(cover), len(uncovered), len(cover)


def main():
    rng = np.random.default_rng(24721)
    out = []
    for n in (800, 1600):
        edges = sample_er(n, 3.0, rng); u, v = edges[:, 0], edges[:, 1]
        t0 = time.time(); lp, x, y = ownership_full(n, u, v)
        row = {"n": n, "lp": lp, "lp_n": lp / n, "rounds": []}
        for sd in range(5):
            k, nu, nc = round_once(n, edges, x, y, np.random.default_rng(1000 + sd))
            row["rounds"].append({"K": k, "K_n": k / n, "uncovered": nu, "cover": nc,
                                  "gap_to_kappa": 0.865201 - k / n})
        row["sec"] = time.time() - t0
        out.append(row); print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2472_lp_orientation_round.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
