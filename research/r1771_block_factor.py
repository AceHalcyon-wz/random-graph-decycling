# -*- coding: utf-8 -*-
"""R1771: block factorisation of the adjacent-pair Delta at cut vertices.

Claim (proved in the doc).  Let G contain the adjacent edges e=uv, f=vw.
(a) If e and f lie in DIFFERENT blocks of G (so v is a cut vertex), then
    Delta_ef(G) = 0.
(b) If e and f lie in the SAME block B, then
        Delta_ef(G) = Delta_ef(B) * Z_{G-E(B)}(t)^2,
    where Z_{G-E(B)} is the forest polynomial of the remaining edges (which
    attach to B only at cut vertices).
Reason: every forest of G splits uniquely into a forest of B and one of the
rest; a cycle cannot use edges of both blocks (two distinct cut vertices of B
are not connected in G - E(B)); and the type (A/B/B'/E/D) of a forest
w.r.t. u,v,w in V(B) is decided by its B-part.

The script verifies (a) and (b) on explicit cactus examples.

usage: python research/r1771_block_factor.py
"""
from __future__ import annotations
import io, json, os, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1765_cycle_background import delta_poly  # noqa: E402

t = sp.symbols('t')


def forest_poly(n, E):
    z = sp.Integer(0)
    m = len(E)
    for mask in range(1 << m):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        ok, k = True, 0
        for i, (x, y) in enumerate(E):
            if (mask >> i) & 1:
                k += 1
                rx, ry = find(x), find(y)
                if rx == ry:
                    ok = False
                    break
                par[rx] = ry
        if ok:
            z += t ** k
    return sp.expand(z)


def main():
    rep = dict(cases=[])
    # case 1: C4 block on 0-3, pendant at 0, triangle at 2
    n = 7
    B = [(0, 1), (1, 2), (2, 3), (3, 0)]
    R = [(0, 4), (2, 5), (5, 6), (6, 2)]
    E = B + R
    dG = delta_poly(n, E, 0, 1)
    dB = delta_poly(4, B, 0, 1)
    ZR = forest_poly(n, R)
    rep['cases'].append(dict(tag='C4+pend+tri', match=bool(sp.expand(dG - dB * ZR ** 2) == 0),
                             dG=str(sp.factor(dG)), pred=str(sp.factor(sp.expand(dB * ZR ** 2)))))
    # case 2: C5 with a tree at vertex 1
    n2 = 8
    B2 = [(i, (i + 1) % 5) for i in range(5)]
    R2 = [(1, 5), (5, 6), (5, 7)]
    E2 = B2 + R2
    dG2 = delta_poly(n2, E2, 0, 1)
    dB2 = delta_poly(5, B2, 0, 1)
    ZR2 = forest_poly(n2, R2)
    rep['cases'].append(dict(tag='C5+tree', match=bool(sp.expand(dG2 - dB2 * ZR2 ** 2) == 0),
                             dG=str(sp.factor(dG2)), pred=str(sp.factor(sp.expand(dB2 * ZR2 ** 2)))))
    # case 3: two triangles sharing vertex 0; e,f in the first block
    n3 = 5
    B3 = [(0, 1), (1, 2), (2, 0)]
    R3 = [(0, 3), (3, 4), (4, 0)]
    E3 = B3 + R3
    dG3 = delta_poly(n3, E3, 0, 1)
    dB3 = delta_poly(3, B3, 0, 1)
    ZR3 = forest_poly(n3, R3)
    rep['cases'].append(dict(tag='C3+C3', match=bool(sp.expand(dG3 - dB3 * ZR3 ** 2) == 0),
                             dG=str(sp.factor(dG3)), pred=str(sp.factor(sp.expand(dB3 * ZR3 ** 2)))))
    # (a) cross-block pairs must give Delta = 0: e in B3, f in R3 sharing vertex 0
    cross = [(0, 1), (3, 4)]  # e=(0,1) in B3, f=(3,4)... need f incident to 0: use (0,3)
    E4 = B3 + R3
    dcross = delta_poly(n3, E4, 0, 3)  # e=(0,1) idx0, f=(0,3) idx3 -> share 0, different blocks
    rep['cross_zero'] = bool(sp.expand(dcross) == 0)
    print('[BLOCK FACTOR]')
    for c in rep['cases']:
        print('  %-12s match=%s  dG=%s' % (c['tag'], c['match'], c['dG']))
    print('  cross-block (shared cut vertex): Delta == 0 ->', rep['cross_zero'])
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1771_block_factor.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
