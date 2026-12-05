# -*- coding: utf-8 -*-
"""R1790: (H2) factorises at cut vertices -- H2(G,g) = 2 Δ(B) Z_{R-g} Z'_R for g outside B.

Setting: e=uv, f=vw in the same block B of G, R = G \\ E(B) nonempty, g in E(R).
Claim:  (H2)(G,g) = 2 Δ_ef(B) · Z_{R-g} · Z'_R,
where Z_{R-g} = forest polynomial of R-g and Z'_R = sum over g-addable forests of
R-g (equivalently Z_{R/g}).

Consequence: with the deletion-contraction identity, coefficient-level Kahn for
all graphs follows from coefficient-level Kahn for 2-connected graphs
(the middle term is then manifestly >= 0).

usage: python research/r1790_h2_block.py
"""
from __future__ import annotations
import io, json, os, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1773_increment import type_polys  # noqa: E402
from r1765_cycle_background import delta_poly  # noqa: E402

t = sp.symbols('t')


def forest_poly(n, edges):
    Z = sp.Integer(0)
    m = len(edges)
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        k = 0
        ok = True
        for i, (x, y) in enumerate(edges):
            if (mask >> i) & 1:
                k += 1
                rx, ry = find(x), find(y)
                if rx == ry:
                    ok = False
                    break
                par[rx] = ry
        if ok:
            Z += t ** k
    return sp.expand(Z)


def z_prime(n, R, g):
    """g-addable forests of R-g (weight t^{|F|})."""
    Rm = [x for x in R if x != g]
    Zp = sp.Integer(0)
    m = len(Rm)
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        k = 0
        ok = True
        for i, (x, y) in enumerate(Rm):
            if (mask >> i) & 1:
                k += 1
                rx, ry = find(x), find(y)
                if rx == ry:
                    ok = False
                    break
                par[rx] = ry
        if not ok:
            continue
        if find(g[0]) != find(g[1]):
            Zp += t ** k
    return sp.expand(Zp)


def h2(n, E, e, f, g, u, v, w):
    E0 = [x for x in E if x not in (e, f, g)]
    z, uu = type_polys(n, E0, u, v, w, extra=g)
    return sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])


def check(name, n, B, R, e, f, u, v, w, gs_eq=None):
    E = [tuple(sorted(x)) for x in (B + R)]
    rows = []
    for g in gs_eq if gs_eq is not None else R:
        g = tuple(sorted(g))
        g = next((x for x in R if tuple(sorted(x)) == g), g)
        H2 = h2(n, E, e, f, g, u, v, w)
        dB = sp.expand(delta_poly(n, [tuple(sorted(x)) for x in B], 0, 1))
        ZRg = forest_poly(n, [tuple(sorted(x)) for x in R if x != g])
        Zp = z_prime(n, [tuple(sorted(x)) for x in R], g)
        pred = sp.expand(2 * dB * ZRg * Zp)
        rows.append(dict(name=name, g=list(g), ok=(sp.expand(H2 - pred) == 0),
                         H2=str(sp.factor(H2))))
        print('  %-10s g=%-8s H2=%-34s ok=%s' % (name, str(g), sp.factor(H2),
                                                 sp.expand(H2 - pred) == 0))
    return rows


def main():
    rows = []
    print('[block factorisation of H2]')
    # (a) triangle block + C4 block at vertex 0
    rows += check('tri+C4', 6, [(0, 1), (1, 2), (0, 2)], [(0, 3), (3, 4), (4, 5), (0, 5)],
                  (0, 1), (1, 2), 0, 1, 2)
    # (b) K4 block + pendant tree
    rows += check('K4+tree', 7, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
                  [(0, 4), (4, 5), (4, 6)], (0, 1), (1, 2), 0, 1, 2)
    # (c) two triangles glued at a vertex, e,f in the first
    rows += check('tri+tri', 5, [(0, 1), (1, 2), (0, 2)], [(0, 3), (3, 4), (0, 4)],
                  (0, 1), (1, 2), 0, 1, 2)
    # (d) block with e,f, plus a single bridge
    rows += check('tri+bridge', 4, [(0, 1), (1, 2), (0, 2)], [(0, 3)],
                  (0, 1), (1, 2), 0, 1, 2)
    ks = [r['ok'] for r in rows]
    print('[summary] n=%d ok=%d bad=%d' % (len(rows), sum(ks), len(ks) - sum(ks)))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1790_h2_block.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rows, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
