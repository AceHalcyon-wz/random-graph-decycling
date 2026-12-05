"""R2240: Hamming diameter of the maximum-pseudoforest family.

For A, A' in PF_K, put Delta = max |A \\ A'|.  Then
    N_K <= sum_{i<=Delta} C(K,i) C(n-K,i) <= (e n / Delta)^{2 Delta},
so (L) follows from Delta = o(n / log n) -- with NO connectivity assumption on
any reconfiguration graph.  This supersedes the j-swap route of R2230-A.
Here we measure Delta (and, for reference, the single-swap diameter) exactly.
"""
import json
import os
from collections import Counter, deque

import numpy as np

OUT = "decycling_results/finiten"


def sample_er(n, c, rng):
    m = int(rng.binomial(n * (n - 1) // 2, c / n))
    allp = [(u, v) for u in range(n) for v in range(u + 1, n)]
    idx = rng.choice(len(allp), size=m, replace=False)
    return [allp[i] for i in idx]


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


def _subsets(n, b):
    if b == 0:
        yield 0
        return
    if b > n:
        return
    x = (1 << b) - 1
    lim = 1 << n
    while x < lim:
        yield x
        u = x & -x; v = x + u
        x = (((v ^ x) >> 2) // u) | v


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


def top_layer(nloc, edges, emasks):
    ALL = (1 << nloc) - 1
    for b in range(0, nloc + 1):
        hits = []
        for B in _subsets(nloc, b):
            A = ALL & ~B
            k = nloc - b
            e = sum(1 for em in emasks if A & em == em)
            if e > k:
                continue
            if is_pf(A, nloc, edges):
                hits.append((A, e))
        if hits:
            return nloc - b, hits
    return 0, []


def analyse(n, c, seed):
    rng = np.random.default_rng(seed)
    edges = sample_er(n, c, rng)
    alive = peel(n, edges)
    core = [v for v in range(n) if alive[v]]
    nc = len(core)
    ci = {v: i for i, v in enumerate(core)}
    ce = [(ci[u], ci[v]) for u, v in edges if alive[u] and alive[v]]
    cem = [(1 << u) | (1 << v) for u, v in ce]
    deg = np.zeros(nc, dtype=np.int64)
    for u, v in ce:
        deg[u] += 1; deg[v] += 1
    D = int(deg.max()) if nc else 0
    K, hits = top_layer(nc, ce, cem)
    masks = [h[0] for h in hits]
    ts = [K - h[1] for h in hits]
    W = len(masks)
    delta = 0
    pair = None
    for i in range(W):
        for j in range(i + 1, W):
            d = bin(masks[i] & ~masks[j]).count("1")
            if d > delta:
                delta = d; pair = (i, j, ts[i], ts[j])
    # single-swap diameter over the whole set (None if disconnected)
    dist = [[-1] * W for _ in range(W)]
    for s in range(W):
        dist[s][s] = 0; q = deque([s])
        while q:
            i = q.popleft()
            for j in range(W):
                if dist[s][j] < 0:
                    x = masks[i] ^ masks[j]
                    if bin(x & masks[i]).count("1") == 1 and bin(x & masks[j]).count("1") == 1:
                        dist[s][j] = dist[s][i] + 1; q.append(j)
    conn = all(dist[0][j] >= 0 for j in range(W))
    diam = max(max(r) for r in dist) if conn else None
    return dict(n=n, c=c, seed=seed, n_core=nc, K=K, N=W, D=D,
                Delta=delta, pair=pair, connected=conn, diam1=diam,
                tmax=max(ts), tmin=min(ts))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for c in (3, 4):
        for n in (22, 24, 26, 28, 30):
            for seed in (1, 2, 3):
                r = analyse(n, c, seed)
                if r is None:
                    continue
                rows.append(r)
                print(f"c={c} n={n} s={seed} nc={r['n_core']} K={r['K']} N={r['N']} "
                      f"Delta={r['Delta']} pair={r['pair']} conn={r['connected']} "
                      f"diam1={r['diam1']} D={r['D']}", flush=True)
    json.dump(rows, open(os.path.join(OUT, "r2240_hamming.json"), "w"), indent=1)
    print("cases", len(rows), "max Delta", max(r["Delta"] for r in rows),
          "max diam1", max((r["diam1"] or 0) for r in rows),
          "Delta<=1 count", sum(1 for r in rows if r["Delta"] <= 1))
