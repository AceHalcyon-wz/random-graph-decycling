# -*- coding: utf-8 -*-
"""R1846: closed form of Delta on trees (and the general Delta / Xi tester).

For a tree T with m edges and terminals u,v,w, let c be the median,
alpha=|cu|, beta=|cv|, gamma=|cw|, s=alpha+beta+gamma.  Then

    Delta(T) = t^(alpha+gamma) * (1+t)^(2m-alpha-gamma-2beta)
               * ((1+t)^beta - t^beta)^2 .

Equivalently, with r = t/(1+t), Z=(1+t)^m, x=r^(alpha+beta), y=r^(beta+gamma),
z=r^(alpha+gamma), sigma=r^s:   Delta/Z^2 = x*y + z - 2*sigma
                                            = r^s (r^(beta/2)-r^(-beta/2))^2 .

The same script exposes Delta(H) and Xi(h) (the deletion-contraction cross
term) for arbitrary (multi)graphs, used by R1832-A/R1838-A/R1840-A/R1842-A.

usage: python research/r1846_tree_delta.py [ntrees]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

t = sp.symbols('t', positive=True)


def types(n, edges, u, v, w):
    m = len(edges)
    c = [sp.Integer(0)] * 5
    for mask in range(1 << m):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        k, ok = 0, True
        for i, (p, q) in enumerate(edges):
            if (mask >> i) & 1:
                k += 1
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
        if not ok:
            continue
        wt = t ** k
        uv, vw, uw = find(u) == find(v), find(v) == find(w), find(u) == find(w)
        if uv and vw:
            c[4] += wt
        elif uv:
            c[1] += wt
        elif vw:
            c[2] += wt
        elif uw:
            c[3] += wt
        else:
            c[0] += wt
    return [sp.expand(x) for x in c]


def Delta(n, E, u, v, w):
    A, B, Bp, Ee, D = types(n, E, u, v, w)
    return sp.expand((B + Ee) * (Bp + Ee) - A * (D - Ee))


def contract(n, E, hidx, u, v, w):
    a, b = sorted(E[hidx])
    mp = {i: (a if i == b else i) for i in range(n)}
    out = []
    for i, (p, q) in enumerate(E):
        if i == hidx:
            continue
        p2, q2 = mp[p], mp[q]
        if p2 != q2:
            out.append((min(p2, q2), max(p2, q2)))
    return out, mp[u], mp[v], mp[w]


def Xi(n, E, hidx, u, v, w):
    Em = [x for i, x in enumerate(E) if i != hidx]
    Ec, u2, v2, w2 = contract(n, E, hidx, u, v, w)
    C1 = types(n, Em, u, v, w)
    C2 = types(n, Ec, u2, v2, w2)
    X1a, X2a, Aa, Ya = C1[1] + C1[3], C1[2] + C1[3], C1[0], C1[4] - C1[3]
    X1b, X2b, Ab, Yb = C2[1] + C2[3], C2[2] + C2[3], C2[0], C2[4] - C2[3]
    return sp.expand(X1a * X2b + X1b * X2a - Aa * Yb - Ab * Ya)


def dist_matrix(n, E):
    INF = 10 ** 9
    d = [[INF] * n for _ in range(n)]
    for i in range(n):
        d[i][i] = 0
    for (p, q) in E:
        d[p][q] = d[q][p] = 1
    for k in range(n):
        for i in range(n):
            for j in range(n):
                if d[i][k] + d[k][j] < d[i][j]:
                    d[i][j] = d[i][k] + d[k][j]
    return d


def tree_formula(n, E, u, v, w):
    d = dist_matrix(n, E)
    c = min(range(n), key=lambda z: d[z][u] + d[z][v] + d[z][w])
    al, be, ga = d[c][u], d[c][v], d[c][w]
    m = n - 1
    return sp.expand(t ** (al + ga) * (1 + t) ** (2 * m - al - ga - 2 * be)
                     * (((1 + t) ** be - t ** be)) ** 2), (al, be, ga)


def nonneg(p):
    P = sp.Poly(sp.expand(p), t)
    return P.is_zero or all(c >= 0 for c in P.all_coeffs())


def main():
    ntr = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    rng = random.Random(777)
    ok = bad = 0
    for _ in range(ntr):
        n = rng.randint(4, 8)
        perm = list(range(n))
        rng.shuffle(perm)
        E = [tuple(sorted((perm[i], rng.choice(perm[:i])))) for i in range(1, n)]
        u, v, w = rng.sample(range(n), 3)
        pred, arms = tree_formula(n, E, u, v, w)
        d = Delta(n, E, u, v, w)
        if sp.expand(pred - d) == 0:
            ok += 1
        else:
            bad += 1
            print('MISMATCH', n, E, (u, v, w), arms, sp.factor(d - pred))
    print('[tree closed form] ok=%d bad=%d nonneg=%s' % (ok, bad, nonneg(Delta(4, [(0, 1), (1, 2), (1, 3)], 0, 2, 3))))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1846_tree_delta.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(dict(ok=ok, bad=bad), indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
