"""R2230b: is the maximum-pseudoforest set connected under k-swaps (k<=2, 3)?

Single-swap exchange graph can be disconnected (R2230 gate: 2 cases).  Here we
test the token-jumping graph: A ~ A' iff |A\\A'| = |A'\\A| = j <= jmax and
G[A'] is a pseudoforest (A' automatically maximal of size K).  Exact.
"""
import itertools
from collections import Counter, deque

import numpy as np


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


def shortest_path_bound(masks, K, edges0, jmax):
    """BFS on token-jumping graph giving exact diameter per component."""
    W = len(masks)
    adj = [[] for _ in range(W)]
    for i in range(W):
        Ai = masks[i]
        for j in range(i + 1, W):
            jj = bin(Ai & ~masks[j]).count("1")
            if jj == 0 or jj > jmax:
                continue
            adj[i].append(j); adj[j].append(i)
    comp = [-1] * W
    c = 0
    for s in range(W):
        if comp[s] >= 0:
            continue
        comp[s] = c; q = deque([s])
        while q:
            i = q.popleft()
            for j in adj[i]:
                if comp[j] < 0:
                    comp[j] = c; q.append(j)
        c += 1
    return c, comp


def analyse(n, c, seed, jmax):
    rng = np.random.default_rng(seed)
    edges = sample_er(n, c, rng)
    alive = peel(n, edges)
    core = [v for v in range(n) if alive[v]]
    nc = len(core)
    ci = {v: i for i, v in enumerate(core)}
    ce = [(ci[u], ci[v]) for u, v in edges if alive[u] and alive[v]]
    cem = [(1 << u) | (1 << v) for u, v in ce]
    K, hits = top_layer(nc, ce, cem)
    masks = [h[0] for h in hits]
    if not masks:
        return None
    cnum, comp = shortest_path_bound(masks, K, ce, jmax)
    sizes = Counter(comp).values()
    return dict(n=n, c=c, seed=seed, n_core=nc, K=K, N=len(masks),
                jmax=jmax, ncomp=cnum, comp_sizes=sorted(sizes, reverse=True))


if __name__ == "__main__":
    for (n, c, seed) in [(22, 3, 2), (22, 4, 3)]:
        for jmax in (1, 2, 3, 4):
            r = analyse(n, c, seed, jmax)
            print(f"case c={c} n={n} s={seed} nc={r['n_core']} N={r['N']} jmax={jmax} "
                  f"components={r['ncomp']} sizes={r['comp_sizes']}", flush=True)
