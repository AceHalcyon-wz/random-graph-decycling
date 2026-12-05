"""R2194-A: flip-graph (single vertex exchange) structure of the family of
maximum pseudoforests.  Measures
  * XOR-distance spectrum over all pairs,
  * the swap graph (A - v + u, both pseudoforest, |A|=K) : components, degree,
    diameter, and the ball-cover bound  N_K <= ball(diam).
"""
import json
import os
import sys
from collections import deque

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
from research.finiten.r2200_teprofile import er_edges, profile  # noqa: E402

OUT = os.path.join("decycling_results", "finiten")
os.makedirs(OUT, exist_ok=True)


def ball(d, K, n):
    """size of a symmetric-difference ball of radius d (upper bd, both sides)"""
    from math import comb
    s = 0
    for j in range(0, d + 1):
        if j <= K and j <= n - K:
            s += comb(K, j) * comb(n - K, j)
    return s


def analyse(n, c, seed):
    ed = er_edges(n, c, seed)
    hist, pf, pc, ex = profile(n, ed)
    K = int(np.nonzero(hist.sum(axis=1) > 0)[0].max())
    sel = [int(a) for a in np.flatnonzero(pf & (pc == K))]
    idx = {a: i for i, a in enumerate(sel)}
    m = len(sel)
    # pairwise XOR distance statistics
    dmins, dmax, dsum, npair = 10 ** 9, 0, 0, 0
    for i in range(m):
        for j in range(i + 1, m):
            d = bin(sel[i] ^ sel[j]).count("1")
            dmins = min(dmins, d)
            dmax = max(dmax, d)
            dsum += d
            npair += 1
    # swap graph
    adj = [[] for _ in range(m)]
    for i, A in enumerate(sel):
        Av = A
        for v in range(n):
            if (A >> v) & 1:
                B0 = A ^ (1 << v)
                for u in range(n):
                    if not ((A >> u) & 1):
                        B = B0 | (1 << u)
                        t = idx.get(B)
                        if t is not None and t not in adj[i]:
                            adj[i].append(t)
    seen = [-1] * m
    comps = []
    for s0 in range(m):
        if seen[s0] >= 0:
            continue
        q = deque([s0])
        seen[s0] = 0
        comp = []
        while q:
            x = q.popleft()
            comp.append(x)
            for y in adj[x]:
                if seen[y] < 0:
                    seen[y] = seen[x] + 1
                    q.append(y)
        comps.append(comp)
    # diameter inside each component (BFS from each vertex; m small)
    diam = 0
    for comp in comps:
        for s0 in comp:
            dist = {s0: 0}
            q = deque([s0])
            while q:
                x = q.popleft()
                for y in adj[x]:
                    if y not in dist:
                        dist[y] = dist[x] + 1
                        q.append(y)
            diam = max(diam, max(dist.values()))
    degs = [len(a) for a in adj]
    out = {
        "n": n, "c": c, "seed": int(seed), "K": K, "NK": m,
        "xdist_min": dmins if npair else None,
        "xdist_max": dmax if npair else None,
        "xdist_mean": (dsum / npair) if npair else None,
        "n_comp": len(comps), "comp_sizes": sorted((len(x) for x in comps), reverse=True),
        "swap_diam": diam,
        "deg_max": max(degs) if degs else 0,
        "deg_mean": (sum(degs) / m) if m else 0,
        "ball_diam": ball(diam, K, n),
        "log_ball": float(np.log(ball(diam, K, n))),
        "slack_vs_NK": float(np.log(ball(diam, K, n)) - np.log(m)) if m else None,
    }
    return out


def main():
    rows = []
    plan = []
    for c in (3, 4):
        for n in (22, 24, 26):
            for seed in (41, 42):
                plan.append((n, c, 770000 + 55 * seed + n))
    for (n, c, seed) in plan:
        r = analyse(n, c, seed)
        rows.append(r)
        print(json.dumps(r, ensure_ascii=False), flush=True)
    with open(os.path.join(OUT, "r2194_flipgraph.json"), "w",
              encoding="utf-8") as f:
        json.dump(rows, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
