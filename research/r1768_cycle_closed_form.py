# -*- coding: utf-8 -*-
"""R1768: closed forms of the five type polynomials on the pure-cycle background.

E0 = C_n, terminals u,v,w in cyclic order with arcs x1 (u->v), x2 (v->w),
x3 (w->u), x1+x2+x3 = n.  Write U=(1+t)^n, V=t^n, a_i = t^{x_i}(1+t)^{n-x_i},
b_i = t^{n-x_i}(1+t)^{x_i}.  Then (inclusion-exclusion; every arc event counts
subsets containing the arc, minus the full set):

    z00 = U - V,
    z10 = U + V - a1 - b1,        z01 = U + V - a2 - b2,
    zA  = U - V + sum_i (b_i - a_i).

Key identities used:  a_i b_i = U V  and  (any pairwise conjunction of the
events "u~v", "v~w", "u~w") = sum_j b_j - 3 V  (all three intersections equal).

The script verifies the four formulas against brute-force forest enumeration on
C_n, n = 5..8, for all ordered terminal triples.

usage: python research/r1768_cycle_closed_form.py [nmax]
"""
from __future__ import annotations
import io, json, os, sys
import sympy as sp

t = sp.symbols('t')


def formulas(n, x1, x2, x3):
    U = (1 + t) ** n
    V = t ** n
    a = [t ** x * (1 + t) ** (n - x) for x in (x1, x2, x3)]
    b = [t ** (n - x) * (1 + t) ** x for x in (x1, x2, x3)]
    z00 = sp.expand(U - V)
    z10 = sp.expand(U + V - a[0] - b[0])
    z01 = sp.expand(U + V - a[1] - b[1])
    zA = sp.expand(U - V + sum(b) - sum(a))
    return z00, z10, z01, zA


def brute(n, u, v, w):
    E0 = [(i, (i + 1) % n) for i in range(n)]
    z00 = sp.Integer(0); z10 = sp.Integer(0); z01 = sp.Integer(0); zA = sp.Integer(0)
    m = len(E0)
    full = (1 << m) - 1
    for mask in range(1 << m):
        if mask == full:
            continue
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        k = 0
        for i, (x, y) in enumerate(E0):
            if (mask >> i) & 1:
                k += 1
                rx, ry = find(x), find(y)
                if rx != ry:
                    par[rx] = ry
        suv, svw, suw = find(u) == find(v), find(v) == find(w), find(u) == find(w)
        z00 += t ** k
        if not suv:
            z10 += t ** k
        if not svw:
            z01 += t ** k
        if not suv and not svw and not suw:
            zA += t ** k
    return sp.expand(z00), sp.expand(z10), sp.expand(z01), sp.expand(zA)


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    rep = dict(checks=0, ok=0, bad=0, fails=[])
    for n in range(5, nmax + 1):
        for u in range(n):
            for v in range(n):
                for w in range(n):
                    if len({u, v, w}) < 3:
                        continue
                    x1, x2, x3 = (v - u) % n, (w - v) % n, (u - w) % n
                    if x1 + x2 + x3 != n or min(x1, x2, x3) < 1:
                        continue
                    zb = brute(n, u, v, w)
                    zf = formulas(n, x1, x2, x3)
                    good = all(sp.simplify(p - q) == 0 for p, q in zip(zb, zf))
                    rep['checks'] += 1
                    rep['ok' if good else 'bad'] += 1
                    if not good and len(rep['fails']) < 4:
                        rep['fails'].append(dict(n=n, uvw=[u, v, w], arcs=[x1, x2, x3]))
        print('  C%d done' % n, flush=True)
    print('[CYCLE CLOSED FORMS] checks=%d ok=%d bad=%d'
          % (rep['checks'], rep['ok'], rep['bad']))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1768_cycle_closed_form.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
