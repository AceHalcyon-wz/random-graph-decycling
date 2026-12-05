"""R1716-C: does the negativity region of Q^c grow with n?

Q^c is the "connected-pair" functional
    Z^c_{p,q} = sum_{F forest of G0, p ~_F q} t^{|F|},
    Q^c(e,f)  = (d_e Z^c)(d_f Z^c) - Z^c d_e d_f Z^c .
R1716-B says the ear-insertion induction closes whenever Q0 >= 0, Q^c >= 0 and
(v^2 Q0 + u^2 Q^c) >= u v C.  The first two were non-negative at t >= 100 on all n <= 5
configurations, while Q^c < 0 does occur for small t.  Here we measure the largest positive
real zero of Q^c as a function of n: if it stays bounded, the ear route is a large-t route;
if it grows with n, the route dies.

Exact integer polynomials; roots by numpy (screening only).
"""

import itertools
import sys

import numpy as np


def forest_masks(n, edges):
    m = len(edges)
    out = []
    for mask in range(1 << m):
        p = list(range(n))

        def find(x):
            while p[x] != x:
                p[x] = p[p[x]]
                x = p[x]
            return x

        ok = True
        for i in range(m):
            if mask >> i & 1:
                a, b = edges[i]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                p[ra] = rb
        if ok:
            out.append(mask)
    return out


def analyse(n, edges, p, q, i, j, masks=None):
    """Return (Q0, Qc, C, QG) as integer polynomials for G = G0 + edge (p,q)."""
    if masks is None:
        masks = forest_masks(n, edges)
    m = len(edges)
    size = m + 2
    Z0 = [0] * size
    Zc = [0] * size
    d0 = [[0] * size for _ in range(2)]
    dc = [[0] * size for _ in range(2)]
    d20 = [0] * size
    d2c = [0] * size
    idx = (i, j)
    for mask in masks:
        k = bin(mask).count("1")
        Z0[k] += 1
        # connectivity of p,q
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        for e in range(m):
            if mask >> e & 1:
                a, b = edges[e]
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        conn = find(p) == find(q)
        if conn:
            Zc[k] += 1
        b0 = mask >> i & 1
        b1 = mask >> j & 1
        if b0:
            d0[0][k - 1] += 1
            if conn:
                dc[0][k - 1] += 1
        if b1:
            d0[1][k - 1] += 1
            if conn:
                dc[1][k - 1] += 1
        if b0 and b1:
            d20[k - 2] += 1
            if conn:
                d2c[k - 2] += 1
    # graph with the added edge
    edges2 = edges + [(p, q)]
    masks2 = forest_masks(n, edges2)
    m2 = len(edges2)
    size2 = m2 + 2
    ZG = [0] * size2
    dG = [[0] * size2 for _ in range(2)]
    d2G = [0] * size2
    for mask in masks2:
        k = bin(mask).count("1")
        ZG[k] += 1
        if mask >> i & 1:
            dG[0][k - 1] += 1
        if mask >> j & 1:
            dG[1][k - 1] += 1
        if (mask >> i & 1) and (mask >> j & 1):
            d2G[k - 2] += 1

    def Q(Z, a, b, ab):
        return sub(mul(a, b), mul(Z, ab))

    Q0 = Q(Z0, d0[0], d0[1], d20)
    Qc = Q(Zc, dc[0], dc[1], d2c)
    C = sub(add(mul(d0[0], dc[1]), mul(dc[0], d0[1])),
            add(mul(Z0, d2c), mul(Zc, d20)))
    QG = Q(ZG, dG[0], dG[1], d2G)
    return Q0, Qc, C, QG


def add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def sub(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


def maxposroot(poly):
    p = list(poly)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    if len(p) <= 1:
        return 0.0
    r = np.roots(list(reversed(p)))
    real = [x.real for x in r if abs(x.imag) < 1e-7 and x.real > 0]
    return max(real) if real else 0.0


def main():
    rng = np.random.default_rng(20261027)
    print("max positive real zero of Q^c vs n  (ear route viability at large t)")
    print("   n   cases   max_root        extremal data")
    for n in (4, 5, 6, 7, 8, 9):
        best = 0.0
        arg = None
        cnt = 0
        if n <= 5:
            prs = list(itertools.combinations(range(n), 2))
            graphs = [[prs[i] for i in range(len(prs)) if mask >> i & 1]
                      for mask in range(1 << len(prs))]
        else:
            graphs = []
            for _ in range(14):
                m = int(rng.integers(n, min(int(1.5 * n) + 1, 12)))
                e = [tuple(sorted(rng.choice(n, 2, replace=False).tolist()))
                     for _ in range(m)]
                graphs.append(list(dict.fromkeys(e)))
        for e0 in graphs:
            if len(e0) < 2 or len(e0) > 11:
                continue
            S = set(e0)
            cand = [(a, b) for a in range(n) for b in range(a + 1, n)
                    if (a, b) not in S]
            if not cand:
                continue
            masks = forest_masks(n, e0)
            for _ in range(min(8, len(cand))):
                p, q = cand[int(rng.integers(len(cand)))]
                for (i, j) in itertools.combinations(range(len(e0)), 2):
                    Q0, Qc, C, QG = analyse(n, e0, p, q, i, j, masks)
                    cnt += 1
                    mr = maxposroot(Qc)
                    if mr > best:
                        best = mr
                        arg = (tuple(e0), (p, q), (e0[i], e0[j]), tuple(Qc))
        print("  %2d  %6d   %.6f    %s" % (n, cnt, best, arg if arg else ""))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
