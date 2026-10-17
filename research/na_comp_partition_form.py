"""R1207-F: block-factorised (bond-lattice / cluster) form of the arboreal gas.

  Z_G(t) = sum_{pi = partition of V into G-connected blocks} prod_{B in pi} t^{|B|-1} tau(G[B])

Consequence: the arboreal gas is a *random connected partition* with block activity
w(B) = t^{|B|-1} tau(G[B]); the connection event {u<->v} is exactly "u,v in one block".
So the compensation inequality becomes a negative-dependence statement for same-block
events of a block-factorised partition measure (the q->0 random-cluster shape), which is
the natural home for an FKG/Molchanov-type attack.
"""
from collections import defaultdict
import itertools, random


def tau(verts, adj):
    """spanning trees of G[verts] by Kirchhoff (exact integer)."""
    k = len(verts)
    if k <= 1:
        return 1
    idx = {v: i for i, v in enumerate(verts)}
    L = [[0] * k for _ in range(k)]
    for i, u in enumerate(verts):
        for w in adj[u]:
            if w in idx and w != u:
                L[i][i] += 1
                L[i][idx[w]] -= 1
    # determinant of reduced (k-1)x(k-1) Laplacian, Bareiss
    M = [row[:] for row in L[:-1]]
    n = k - 1
    sign = 1
    prev = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]; sign = -sign
        for r in range(c + 1, n):
            for cc in range(c + 1, n):
                M[r][cc] = (M[r][cc] * M[c][c] - M[r][c] * M[c][cc]) // prev
            M[r][c] = 0
        prev = M[c][c]
    return sign * M[n - 1][n - 1] if n else 1


def connected(sub, adj):
    s = set(sub)
    if not s:
        return True
    start = next(iter(s)); seen = {start}; stack = [start]
    while stack:
        u = stack.pop()
        for w in adj[u]:
            if w in s and w not in seen:
                seen.add(w); stack.append(w)
    return len(seen) == len(s)


def partitions(items):
    if not items:
        yield []
        return
    def rec(rest, acc):
        if not rest:
            yield [list(b) for b in acc]; return
        x = rest[0]; r2 = rest[1:]
        for i in range(len(acc)):
            acc[i].append(x)
            yield from rec(r2, acc)
            acc[i].pop()
        acc.append([x]); yield from rec(r2, acc); acc.pop()
    yield from rec(list(items), [])


def Z_part(nv, edges):
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    cnt = defaultdict(int)
    for pi in partitions(range(nv)):
        ok = all(connected(B, adj) for B in pi)
        if not ok:
            continue
        deg = sum(len(B) - 1 for B in pi)
        wt = 1
        for B in pi:
            sub = {v: {w for w in adj[v] if w in set(B)} for v in B}
            wt *= tau(B, sub)
        cnt[deg] += wt
    return cnt


def Z_forest(nv, edges):
    cnt = defaultdict(int)
    for mask in range(1 << len(edges)):
        es = [edges[i] for i in range(len(edges)) if (mask >> i) & 1]
        p = list(range(nv))

        def f(x):
            while p[x] != x:
                p[x] = p[p[x]]; x = p[x]
            return x
        cyc = False
        for a, b in es:
            ra, rb = f(a), f(b)
            if ra == rb:
                cyc = True; break
            p[ra] = rb
        if not cyc:
            cnt[len(es)] += 1
    return cnt


rng = random.Random(4)
bad = 0
cases = [
    (3, [(0, 1), (1, 2), (0, 2)]),
    (4, [(0, 1), (1, 2), (2, 3), (0, 3)]),
    (4, [(0, 1), (0, 2), (0, 3)]),
    (4, [(0, 1), (1, 2), (0, 2), (2, 3)]),
    (1, []), (2, []), (3, [(0, 1)]),
]
for nv in range(2, 6):
    for _ in range(40):
        edges = []
        for a, b in itertools.combinations(range(nv), 2):
            if rng.random() < rng.choice([0.3, 0.5, 0.8]):
                edges.append((a, b))
        cases.append((nv, edges))
for nv, edges in cases:
    A = dict(Z_forest(nv, edges)); B = dict(Z_part(nv, edges))
    if A != B:
        bad += 1
        print("MISMATCH", nv, edges, A, B)
print(f"TEST F (block-factorised partition form): {len(cases)} graphs, mismatches = {bad}")
