"""R2260/R2271: exact top-layer search for maximum pseudoforests on the 2-core.

Pruning (all necessary conditions, so the enumeration stays exact):
  sigma_B >= m - nc + b + e(B)   (from e(A) <= |A|)
  deg(v) - |N(v) n B| >= 2       (per-vertex 2-domination)
DFS over vertices sorted by degree descending, with the sum of the `rem` largest
remaining degrees as an upper bound on the achievable sigma.

R2271 addition: also returns the Hamming diameter Delta = max |A \\ A'| of the
maximum-pseudoforest family.
"""
import json
import math
import os
import time
from collections import Counter

import numpy as np

OUT = "decycling_results/finiten"


def sample_er(n, c, rng):
    m = int(rng.binomial(n * (n - 1) // 2, c / n))
    seen, out = set(), []
    while len(out) < m:
        u = int(rng.integers(0, n)); v = int(rng.integers(0, n))
        if u == v:
            continue
        if u > v:
            u, v = v, u
        if (u, v) in seen:
            continue
        seen.add((u, v)); out.append((u, v))
    return out


def peel(n, edges):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v); adj[v].append(u)
    deg = np.fromiter((len(a) for a in adj), dtype=np.int64, count=n)
    alive = np.ones(n, dtype=bool)
    st = list(np.nonzero(deg <= 1)[0])
    while st:
        v = st.pop()
        if not alive[v]:
            continue
        alive[v] = False
        for w in adj[v]:
            if alive[w]:
                deg[w] -= 1
                if deg[w] <= 1:
                    st.append(w)
    return alive


def is_pf(mask, n, edges):
    par = list(range(n)); sz = [1] * n

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x

    for u, v in edges:
        if (mask >> u) & 1 and (mask >> v) & 1:
            ru, rv = find(u), find(v)
            if ru != rv:
                if sz[ru] < sz[rv]:
                    ru, rv = rv, ru
                par[rv] = ru; sz[ru] += sz[rv]
    ec = Counter(); vc = Counter()
    for u, v in edges:
        if (mask >> u) & 1 and (mask >> v) & 1:
            ec[find(u)] += 1
    for x in range(n):
        if (mask >> x) & 1:
            vc[find(x)] += 1
    for r, vv in vc.items():
        if ec.get(r, 0) > vv:
            return False
    return True


def core_top_layer(nc, ce, deg, budget=40_000_000):
    m = len(ce)
    order = sorted(range(nc), key=lambda v: -deg[v])
    dsort = [deg[v] for v in order]
    suf = [0] * (nc + 1)
    for i in range(nc - 1, -1, -1):
        suf[i] = suf[i + 1] + dsort[i]
    nbr = [0] * nc
    for u, v in ce:
        nbr[u] |= 1 << v
        nbr[v] |= 1 << u
    em = [(1 << u) | (1 << v) for u, v in ce]
    All = (1 << nc) - 1
    nodes = 0
    for b in range(0, nc + 1):
        found = []
        stack = [(0, 0, 0, 0)]
        while stack:
            i, cnt, sig, mb = stack.pop()
            nodes += 1
            if nodes > budget:
                raise RuntimeError("budget")
            if cnt == b:
                eB = 0
                for emm in em:
                    if mb & emm == emm:
                        eB += 1
                if sig < m - nc + b + eB:
                    continue
                A = All & ~mb
                k = nc - b
                if m - sig + eB > k:
                    continue
                if is_pf(A, nc, ce):
                    found.append((k, A))
                continue
            rem = b - cnt
            if nc - i < rem:
                continue
            need = m - nc + b
            if sig + (suf[i] - suf[min(i + rem, nc)]) < need:
                continue
            v = order[i]
            mb2 = mb | (1 << v)
            ok2 = deg[v] - bin(mb2 & nbr[v]).count("1") >= 2
            stack.append((i + 1, cnt, sig, mb))
            if ok2:
                stack.append((i + 1, cnt + 1, sig + dsort[i], mb2))
        if found:
            return found[0][0], [A for _, A in found], nodes
    return 0, [], nodes


def run(n, c, seed, budget=40_000_000):
    rng = np.random.default_rng(seed)
    edges = sample_er(n, c, rng)
    alive = peel(n, edges)
    core = [v for v in range(n) if alive[v]]
    nc = len(core)
    ci = {v: i for i, v in enumerate(core)}
    ce = [(ci[u], ci[v]) for u, v in edges if alive[u] and alive[v]]
    deg = np.zeros(nc, dtype=np.int64)
    for u, v in ce:
        deg[u] += 1; deg[v] += 1
    t0 = time.time()
    K, masks, nodes = core_top_layer(nc, ce, deg, budget)
    N = len(masks)
    delta = 0
    for i in range(N):
        for j in range(i + 1, N):
            d = bin(masks[i] & ~masks[j]).count("1")
            if d > delta:
                delta = d
    return dict(n=n, c=c, seed=seed, n_core=nc, K=K, N=N, Delta=delta,
                nodes=nodes, sec=round(time.time() - t0, 1),
                logN_over_nc=(math.log(N) / nc if N else 0.0))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for n in (60, 70, 80):
        for s in (1, 2, 3, 4, 5):
            try:
                r = run(n, 3, s)
            except RuntimeError:
                print(f"n={n} s={s} BUDGET", flush=True)
                continue
            rows.append(r)
            print(f"n={n} s={s} nc={r['n_core']} K={r['K']} N={r['N']} "
                  f"Delta={r['Delta']} {r['sec']}s", flush=True)
    json.dump(rows, open(os.path.join(OUT, "r2271_delta.json"), "w"), indent=1)
    if rows:
        print("max Delta", max(r["Delta"] for r in rows),
              "max N", max(r["N"] for r in rows),
              "nc max", max(r["n_core"] for r in rows))
