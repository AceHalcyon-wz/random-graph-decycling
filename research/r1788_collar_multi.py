# -*- coding: utf-8 -*-
"""R1788: the collar inequality is robust under parallel edges (multigraphs).

Same hypotheses as R1785-A, but E may contain parallel edges (in the core, on
v-y, or at u/w).  Claim: (H2)(G,g) - 2 t^2 (1+t)^3 Y_H^2 >= 0 coefficientwise.

usage: python research/r1788_collar_multi.py
"""
from __future__ import annotations
import io, json, os, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')
N = 9
E_BASE = [(0, 2), (0, 3), (1, 2), (1, 3), (0, 4), (1, 4)]
CORE = [(0, 1), (0, 5), (1, 5), (5, 6)]


def h2_mult(E, idx_drop, g, u, v, w):
    E0 = [E[m] for m in range(len(E)) if m not in idx_drop]
    z, uu = type_polys(N, E0, u, v, w, extra=g)
    return sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])


def Y_core(n, core, s=0, tt=1):
    Y = sp.Integer(0)
    m = len(core)
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        k = 0
        ok = True
        for i, (x, y) in enumerate(core):
            if (mask >> i) & 1:
                k += 1
                rx, ry = find(x), find(y)
                if rx == ry:
                    ok = False
                    break
                par[rx] = ry
        if not ok:
            continue
        if find(s) != find(tt):
            Y += t ** k
    return sp.expand(Y)


def nonneg(p, D=40):
    P = sp.Poly(sp.expand(p), t) if sp.expand(p) != 0 else None
    return all((P.coeff_monomial(t ** k) if P is not None else 0) >= 0 for k in range(D))


def main():
    cases = {
        'pure': [],
        'dbl-0-1': [(0, 1)],
        'dbl-0-5': [(0, 5)],
        'dbl-1-5': [(1, 5)],
        'dbl-0-2': [(0, 2)],
        'tri-1-5': [(1, 5), (1, 5)],
    }
    e, f, g = (0, 2), (0, 3), (1, 4)
    Y = Y_core(N, CORE, 0, 1)
    rows = []
    for name, extra in cases.items():
        E = [tuple(sorted(x)) for x in E_BASE + CORE + extra]
        drop = set()
        for val in (e, f, g):
            for m, x in enumerate(E):
                if x == val and m not in drop:
                    drop.add(m)
                    break
        H2 = h2_mult(E, drop, g, 2, 0, 3)
        d = sp.expand(H2 - 2 * t ** 2 * (1 + t) ** 3 * Y ** 2)
        kind = 'eq' if d == 0 else ('pos' if nonneg(d) else 'NEG')
        rows.append(dict(name=name, kind=kind, diff=str(sp.factor(d))))
        print('  %-9s %s  %s' % (name, kind, str(sp.factor(d))[:60]))
    ks = [r['kind'] for r in rows]
    print('[summary] n=%d eq=%d pos=%d NEG=%d' % (len(rows), ks.count('eq'),
                                                  ks.count('pos'), ks.count('NEG')))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1788_collar_multi.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rows, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
