"""R2230: Lipschitz constraint between the layer index t and the swap distance.

Claim tested (PROVED-2 lines; exhaustive gate here):
   for A, A' in PF_K(G):        |t(A) - t(A')| <= sum_{v in A symdiff A'} deg_G(v)  <=  D * |A symdiff A'| ,
   hence                       |t(A) - t(A')| <= 2 D * dist_swap(A, A') ,
   hence                       diam >= spread(t) / (2D) .
Mechanism: t = K - e, and an edge changes membership only if it touches A symdiff A'.
Also records the measured ratio spread/(2D*diam) (looseness) and the exchange diameter.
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
    if not hits:
        return None
    masks = [h[0] for h in hits]
    ts = [K - h[1] for h in hits]
    W = len(masks)
    # swap graph (single-vertex exchanges) BFS all pairs
    dist = [[-1] * W for _ in range(W)]
    for s in range(W):
        dist[s][s] = 0
        q = deque([s])
        while q:
            i = q.popleft()
            for j in range(W):
                if dist[s][j] < 0:
                    x = masks[i] ^ masks[j]
                    if bin(x & masks[i]).count("1") == 1 and bin(x & masks[j]).count("1") == 1:
                        dist[s][j] = dist[s][i] + 1
                        q.append(j)
    connected = all(dist[0][j] >= 0 for j in range(W))
    diam = max(max(r) for r in dist) if connected else None
    viol = 0
    worst = 0.0
    for i in range(W):
        for j in range(i + 1, W):
            sd = sum(int(deg[v]) for v in range(nc) if ((masks[i] ^ masks[j]) >> v) & 1)
            if abs(ts[i] - ts[j]) > sd:
                viol += 1
            # compare against the diameter-based bound
            if dist[i][j] > 0:
                worst = max(worst, abs(ts[i] - ts[j]) / (2 * D * dist[i][j]))
    spread = max(ts) - min(ts)
    return dict(n=n, c=c, seed=seed, n_core=nc, D=D, K=K, N=W,
                tmax=max(ts), tmin=min(ts), spread=spread,
                diam=diam, connected=connected,
                viol_degsum=viol,
                lb_diam_from_spread=(spread / (2 * D) if D else 0.0),
                worst_ratio=worst)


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
                print(f"c={c} n={n} s={seed} nc={r['n_core']} D={r['D']} N={r['N']} "
                      f"t in [{r['tmin']},{r['tmax']}] spread={r['spread']} diam={r['diam']} "
                      f"conn={r['connected']} viol={r['viol_degsum']} "
                      f"spread/(2D)={r['lb_diam_from_spread']:.2f} worst={r['worst_ratio']:.3f}",
                      flush=True)
    json.dump(rows, open(os.path.join(OUT, "r2230_lipschitz.json"), "w"), indent=1)
    print("cases", len(rows), "violations", sum(r["viol_degsum"] for r in rows),
          "max spread/(2D)", max(r["lb_diam_from_spread"] for r in rows),
          "max worst_ratio", max(r["worst_ratio"] for r in rows))
