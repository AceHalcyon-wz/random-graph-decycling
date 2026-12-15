# -*- coding: utf-8 -*-
"""Core-degree threshold plus block cycle-rank deletion bound."""
import json
import sys
from collections import deque
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def sample_er(n, c, rng):
    total = n * (n - 1) // 2
    m = int(rng.binomial(total, c / n))
    flat = rng.choice(total, size=m, replace=False)
    rows = np.arange(n, dtype=np.int64)
    starts = rows * (2 * n - rows - 1) // 2
    i = np.searchsorted(starts, flat, side="right") - 1
    assert np.all(starts[i] <= flat)
    assert np.all(starts[i + 1] > flat)
    j = flat - i * (2 * n - i - 1) // 2 + i + 1
    return np.column_stack([i, j]).astype(np.int32)


def core_decomp(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(int(b)); adj[b].append(int(a))
    deg = np.array([len(x) for x in adj], dtype=np.int32)
    alive = np.ones(n, dtype=bool)
    q = deque(np.flatnonzero(deg <= 1).tolist())
    while q:
        v = q.popleft()
        if not alive[v]:
            continue
        alive[v] = False
        for w in adj[v]:
            if alive[w]:
                deg[w] -= 1
                if deg[w] <= 1:
                    q.append(w)
    core = np.flatnonzero(alive)
    cdeg = np.zeros(n, dtype=np.int32)
    for v in core:
        cdeg[v] = sum(alive[w] for w in adj[v])
    return core, cdeg, adj


def low_rank(n, edges, core, cdeg, threshold):
    low = set(int(v) for v in core if cdeg[v] < threshold)
    parent = {v: v for v in low}
    size = {v: 1 for v in low}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    e = 0
    for a, b in edges:
        a = int(a); b = int(b)
        if a not in low or b not in low:
            continue
        e += 1
        ra, rb = find(a), find(b)
        if ra != rb:
            if size[ra] < size[rb]:
                ra, rb = rb, ra
            parent[rb] = ra; size[ra] += size[rb]
    comps = len({find(v) for v in low})
    v = len(low)
    rank = e - v + comps
    high = int(np.sum(cdeg[core] >= threshold))
    return high, v, e, comps, rank, high + rank // 2


def main():
    rng = np.random.default_rng(24710)
    out = []
    for n in (4000, 12000, 30000):
        for c in (3.0, 4.0):
            edges = sample_er(n, c, rng)
            core, cdeg, adj = core_decomp(n, edges)
            row = {"n": n, "c": c, "m": int(len(edges)), "core": int(len(core)), "thresholds": []}
            for threshold in range(3, 16):
                high, v, e, comps, rank, bound = low_rank(n, edges, core, cdeg, threshold)
                row["thresholds"].append({"L": threshold, "high": high, "low_v": v,
                                          "low_e": e, "components": comps, "rank": rank,
                                          "E0_bound": bound, "E0_frac": bound / n})
            out.append(row)
            print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2471_core_rank_threshold.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
