# -*- coding: utf-8 -*-
"""Extend the feasible LP floor set by fractional vertices."""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x


def sample_er(n, c, rng):
    total = n * (n - 1) // 2
    m = int(rng.binomial(total, c / n))
    flat = rng.choice(total, size=m, replace=False)
    rows = np.arange(n, dtype=np.int64)
    starts = rows * (2 * n - rows - 1) // 2
    i = np.searchsorted(starts, flat, side="right") - 1
    j = flat - starts[i] + i + 1
    return np.column_stack([i, j]).astype(np.int32)


def extend(n, edges, x, mode, seed=1):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(int(b)); adj[b].append(int(a))
    parent = list(range(n)); size = [1] * n; excess = [-1] * n
    kept = np.zeros(n, dtype=bool)
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for v in np.flatnonzero(x >= 1 - 1e-7):
        v = int(v); kept[v] = True
        roots = []
        for w in adj[v]:
            if kept[w]:
                roots.append(find(w))
        for q in set(roots):
            a, b = find(v), q
            if a == b: continue
            if size[a] < size[b]: a, b = b, a
            parent[b] = a; size[a] += size[b]; excess[a] += excess[b]
        excess[find(v)] += sum(kept[w] for w in adj[v])
    frac = np.flatnonzero((x > 1e-7) & (x < 1 - 1e-7))
    if mode == "desc": order = frac[np.argsort(-x[frac])]
    elif mode == "asc": order = frac[np.argsort(x[frac])]
    else:
        rng = np.random.default_rng(seed); order = rng.permutation(frac)
    rejected = 0
    for v in order:
        v = int(v); roots = [find(w) for w in adj[v] if kept[w]]
        r = len(roots); uniq = set(roots); z = sum(excess[q] == 0 for q in uniq)
        if r - len(uniq) + z <= 1:
            kept[v] = True
            for q in uniq:
                a, b = find(v), q
                if a == b: continue
                if size[a] < size[b]: a, b = b, a
                parent[b] = a; size[a] += size[b]; excess[a] += excess[b]
            excess[find(v)] += r
        else:
            rejected += 1
    return int(kept.sum()), int(frac.sum()), rejected


def main():
    rng = np.random.default_rng(24720)
    out = []
    for n in (800, 1600, 3200):
        c = 3.0
        edges = sample_er(n, c, rng)
        u, v = edges[:, 0], edges[:, 1]
        t0 = time.time(); lp, x = ownership_x(n, u, v)
        row = {"n": n, "m": int(len(edges)), "lp": lp, "lp_n": lp / n, "modes": []}
        for mode in ("desc", "asc", "random"):
            k, nf, rej = extend(n, edges, x, mode)
            row["modes"].append({"mode": mode, "K": k, "K_n": k / n,
                                 "E0_n": 1 - k / n, "frac": nf, "rejected": rej,
                                 "gap_to_kappa": 0.865201 - k / n})
        row["sec"] = time.time() - t0
        out.append(row); print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2472_lp_floor_extend.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
