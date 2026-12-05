# -*- coding: utf-8 -*-
"""R1787: the collar theorem WITHOUT any degree condition on c0.

Hypotheses: e=uv, f=vw; exists y != v with u,w ~ y; exists c0 not in {u,w}
with v ~ c0 and y ~ c0 (c0 a common neighbour of v,y).  All other edges at c0
(to the core, to u, to w) are arbitrary.  Set g = y c0, H = G - {u,w,c0}.
Claim:  (H2)(G,g) - 2 t^2 (1+t)^3 Y_H^2  >= 0 coefficientwise, where
Y_H = forests of H with v ≁ y.  Equality in the pure-collar case.

usage: python research/r1787_collar_free.py [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


def h2(n, E, e, f, g, u, v, w):
    E = [tuple(sorted(x)) for x in E]
    E0 = [x for x in E if x not in (e, f, g)]
    z, uu = type_polys(n, E0, u, v, w, extra=g)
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


def nonneg(p, D=44):
    P = sp.Poly(sp.expand(p), t) if sp.expand(p) != 0 else None
    return all((P.coeff_monomial(t ** k) if P is not None else 0) >= 0 for k in range(D))


def report(name, E, core, rows):
    E = [tuple(sorted(x)) for x in E]
    if len(set(E)) != len(E) or any(x == y for x, y in E):
        rows.append(dict(name=name, kind='skip'))
        return
    H2 = h2(9, E, (0, 2), (0, 3), (1, 4), 2, 0, 3)
    Y = Y_core(9, core, 0, 1)
    d = sp.expand(H2 - 2 * t ** 2 * (1 + t) ** 3 * Y ** 2)
    kind = 'eq' if d == 0 else ('pos' if nonneg(d) else 'NEG')
    rows.append(dict(name=name, kind=kind, diff=str(sp.factor(d))))
    print('  %-12s %s  %s' % (name, kind, str(sp.factor(d))[:70]))


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 41
    rng = random.Random(seed)
    rows = []
    print('[collar-free]')
    fixed = [
        ('pure', [(0, 2), (0, 3), (1, 2), (1, 3), (0, 4), (1, 4), (0, 1), (0, 5), (1, 5)],
         [(0, 1), (0, 5), (1, 5)]),
        ('c0-u', [(0, 2), (0, 3), (1, 2), (1, 3), (0, 4), (1, 4), (0, 1), (0, 5), (1, 5), (4, 2)],
         [(0, 1), (0, 5), (1, 5)]),
        ('c0-w', [(0, 2), (0, 3), (1, 2), (1, 3), (0, 4), (1, 4), (0, 1), (0, 5), (1, 5), (4, 3)],
         [(0, 1), (0, 5), (1, 5)]),
        ('c0-uw', [(0, 2), (0, 3), (1, 2), (1, 3), (0, 4), (1, 4), (0, 1), (0, 5), (1, 5), (4, 2), (4, 3)],
         [(0, 1), (0, 5), (1, 5)]),
        ('c0-core', [(0, 2), (0, 3), (1, 2), (1, 3), (0, 4), (1, 4), (0, 1), (0, 5), (1, 5), (4, 5)],
         [(0, 1), (0, 5), (1, 5)]),
    ]
    for (nm, E, core) in fixed:
        report(nm, E, core, rows)
    for trial in range(12):
        core = [(x, y) for x in range(5, 9) for y in range(x + 1, 9) if rng.random() < 0.5]
        if rng.random() < 0.5:
            core.append((0, 1))
        core += [(0, v) for v in range(5, 9) if rng.random() < 0.5]
        core += [(1, v) for v in range(5, 9) if rng.random() < 0.5]
        extra = [(4, rng.choice([0, 1, 2, 3, 5, 6, 7, 8])) for _ in range(rng.randint(0, 2))]
        E = [(0, 2), (0, 3), (1, 2), (1, 3), (0, 4), (1, 4)] + core + extra
        report('rand%d' % trial, E, core, rows)
    ks = [r['kind'] for r in rows]
    print('[summary] n=%d eq=%d pos=%d NEG=%d skip=%d'
          % (len(rows), ks.count('eq'), ks.count('pos'), ks.count('NEG'), ks.count('skip')))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1787_collar_free.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rows, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
