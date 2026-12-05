# -*- coding: utf-8 -*-
"""R1791: the 2-sum forest identity and the 5-terminal interface obstruction.

Identity: G = A ∪ B with A ∩ B = {x,y} (no shared edges), then
    Z_G = Z_A Z_B − a1 b1,
where a1 = # forests of A with x~y, b1 = # forests of B with x~y
(a cycle of the union must alternate between A and B, hence use an x-y path in
each part).

Obstruction (D-289): for the five type counts the union's connectivity of
{u,v,w} may route through B via (x,y), so the A-side data needed at a 2-sum is
the joint distribution over the 52 partitions of {u,v,w,x,y} (Bell(5)=52),
not the 4 numbers (z00,z10,z01,zA); hence no 2-terminal factorisation.

usage: python research/r1791_2sum.py
"""
from __future__ import annotations
import io, json, os, sys
import sympy as sp

t = sp.symbols('t')


def forest_poly(n, edges, conn=None):
    """Weighted forest count; if conn=(x,y), return (Z, Z_with_x~y)."""
    Z = sp.Integer(0)
    Zc = sp.Integer(0)
    m = len(edges)
    for mask in range(1 << m):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        k = 0
        ok = True
        for i, (a, b) in enumerate(edges):
            if (mask >> i) & 1:
                k += 1
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if not ok:
            continue
        Z += t ** k
        if conn is not None and find(conn[0]) == find(conn[1]):
            Zc += t ** k
    return (sp.expand(Z), sp.expand(Zc)) if conn is not None else sp.expand(Z)


def main():
    tests = [
        ('diamond', 6, [(0, 1), (1, 2), (0, 2)], [(0, 3), (3, 2)], 0, 2),
        ('tri+C4', 6, [(0, 1), (1, 2), (0, 2)], [(0, 3), (3, 4), (4, 2), (0, 2)], 0, 2),
        ('K4split', 7, [(0, 5), (5, 1), (1, 6), (0, 6)], [(0, 3), (3, 4), (4, 2), (0, 2)], 0, 2),
    ]
    rows = []
    for (name, n, A, B, x, y) in tests:
        G = [tuple(sorted(e)) for e in A + B]
        zG = forest_poly(n, G)
        zA, a1 = forest_poly(n, A, (x, y))
        zB, b1 = forest_poly(n, B, (x, y))
        ok = sp.expand(zG - (zA * zB - a1 * b1)) == 0
        rows.append(dict(name=name, ok=ok, Z_G=str(sp.factor(zG))))
        print('  %-9s ok=%s  Z_G=%s' % (name, ok, sp.factor(zG)))
    print('[summary] ok=%d/%d ; interface states needed = Bell(5) = 52'
          % (sum(r['ok'] for r in rows), len(rows)))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1791_2sum.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rows, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
