# -*- coding: utf-8 -*-
"""R1789: collar coverage in the ER 2-core + two route no-gos.

(1) Coverage: G(n, c/n), n=2e4, c=3; 2-core; sample adjacent edge pairs (e,f)
    and test the weak collar (u,w share a neighbour y != v) and the full collar
    (plus a common neighbour of v,y).
(2) D-286: minimise c^T K z over the transport polytope c_X <= sum_{tau<=X} z_tau
    (contraction only adds connectivity).  Vertex analysis gives
        min = - z_A (z_B + z_B' + 2 z_D) <= 0,
    so type-monotonicity alone cannot prove (H2) >= 0.
(3) D-287: top-shell coefficient of (H2) is 2 x square only in 4/22 random cases.

usage: python research/r1789_collar_coverage.py
"""
from __future__ import annotations
import io, json, math, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

t = sp.symbols('t')


def er_coverage(n=20000, c=3.0, pairs=40000, seed=7):
    rng = random.Random(seed)
    m = int(c * n / 2)
    E = set()
    adj = [set() for _ in range(n)]
    while len(E) < m:
        u = rng.randrange(n)
        v = rng.randrange(n)
        if u == v:
            continue
        a, b = (u, v) if u < v else (v, u)
        if (a, b) in E:
            continue
        E.add((a, b))
        adj[a].add(b)
        adj[b].add(a)
    deg = [len(s) for s in adj]
    alive = [True] * n
    stack = [i for i in range(n) if deg[i] <= 1]
    while stack:
        u = stack.pop()
        if not alive[u]:
            continue
        alive[u] = False
        for v in adj[u]:
            if alive[v]:
                deg[v] -= 1
                if deg[v] <= 1:
                    stack.append(v)
    core_edges = [(u, v) for (u, v) in E if alive[u] and alive[v]]
    inc = {}
    for (u, v) in core_edges:
        inc.setdefault(u, []).append(v)
        inc.setdefault(v, []).append(u)
    nodes = list(inc.keys())
    trials = weak = collar = 0
    for _ in range(pairs):
        v = rng.choice(nodes)
        if len(inc[v]) < 2:
            continue
        u, w = rng.sample(inc[v], 2)
        trials += 1
        common = (adj[u] & adj[w]) - {v}
        if not common:
            continue
        weak += 1
        for y in common:
            if (adj[v] & adj[y]) - {u, w}:
                collar += 1
                break
    return dict(n=n, c=c, core_nodes=sum(1 for i in range(n) if alive[i]),
                core_edges=len(core_edges), trials=trials, weak=weak, collar=collar)


def lp_bound():
    zA, zB, zBp, zE, zD = sp.symbols('zA zB zBp zE zD')
    z = dict(A=zA, B=zB, Bp=zBp, E=zE, D=zD)
    Kz = dict(A=zE - zD, B=zBp + zE, Bp=zB + zE, E=zA + zB + zBp + 2 * zE, D=-zA)
    allowed = dict(A=['A', 'B', 'Bp', 'E'], B=['B', 'D'], Bp=['Bp', 'D'],
                   E=['E', 'D'], D=['D'])
    # sign facts for z >= 0: Kz_B, Kz_Bp, Kz_E >= 0 and Kz_D = -zA <= 0;
    # hence the vertex minima are: A -> zE - zD (others are >= zE >= zE-zD),
    # B, B', E -> -zA, D -> -zA.
    expr = zA * (zE - zD) + (zB + zBp + zE + zD) * (-zA)
    assert sp.expand(expr - (-zA * (zB + zBp + 2 * zD))) == 0
    return sp.factor(sp.expand(expr))


def top_shell(ntrials=40, seed=202, n=6):
    import r1749_vertex_atoms as Ao
    from r1773_increment import type_polys
    rng = random.Random(seed)
    rows = []
    for _ in range(ntrials):
        E = [(x, y) for x in range(n) for y in range(x + 1, n) if rng.random() < 0.45]
        if len(E) < 4:
            continue
        pairs = [(i, j) for i in range(len(E)) for j in range(i + 1, len(E))
                 if Ao.orient(E, i, j)]
        if not pairs:
            continue
        i, j = rng.choice(pairs)
        u, v, w, _ = Ao.orient(E, i, j)
        cand = [k for k in range(len(E)) if k not in (i, j) and E[k] != E[i] and E[k] != E[j]]
        if not cand:
            continue
        k = rng.choice(cand)
        g = E[k]
        E0 = [x for x in E if x not in (E[i], E[j], g)]
        z, uu = type_polys(n, E0, u, v, w, extra=g)
        val = sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])
        if val == 0:
            continue
        P = sp.Poly(val, t)
        d = P.degree()
        c = int(P.coeff_monomial(t ** d))
        sq = (c % 2 == 0) and int(math.isqrt(c // 2)) ** 2 == c // 2
        rows.append(dict(deg=d, lead=c, two_square=sq))
    return rows


def main():
    rep = {}
    rep['coverage'] = er_coverage()
    print('[coverage]', rep['coverage'])
    lb = lp_bound()
    rep['lp_bound'] = str(lb)
    print('[LP] min over transport polytope =', lb)
    rows = top_shell()
    rep['top_shell'] = rows
    k = sum(1 for r in rows if r['two_square'])
    print('[top-shell] 2x square: %d/%d; leads=%s' % (k, len(rows), [r['lead'] for r in rows]))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1789_collar_coverage.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
