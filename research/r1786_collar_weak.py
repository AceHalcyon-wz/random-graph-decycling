# -*- coding: utf-8 -*-
"""R1786: weakened collar -- (H2) >= 2 t^2 (1+t)^3 Y_H^2 with extra edges at u,w.

Hypotheses: e=uv, f=vw; exists y != v with u,w ~ y; exists c0 with N(c0)={v,y};
g = y c0; H = G - {u,w,c0}; Y_H = forests of H with v≁y.
Claim: (H2)(G,g) - 2t^2(1+t)^3 Y_H^2 >= 0 coefficientwise; equality iff u,w have
no further neighbours.

usage: python research/r1786_collar_weak.py [seed]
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


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    rng = random.Random(seed)
    n = 9
    rows = []
    trial = 0
    while len(rows) < 11 and trial < 40:
        trial += 1
        core = [(x, y) for x in range(5, 9) for y in range(x + 1, 9) if rng.random() < 0.5]
        if rng.random() < 0.6:
            core.append((0, 1))
        core += [(0, v) for v in range(5, 9) if rng.random() < 0.5]
        core += [(1, v) for v in range(5, 9) if rng.random() < 0.5]
        extra = []
        for uu in (2, 3):
            for _ in range(rng.randint(0, 2)):
                extra.append((uu, rng.choice([0, 1, 5, 6, 7, 8])))
        E = [(0, 2), (0, 3), (1, 2), (1, 3), (0, 4), (1, 4)] + core + extra
        E = [tuple(sorted(x)) for x in E]
        if len(set(E)) != len(E) or any(x == y for x, y in E):
            continue
        H2 = h2(n, E, (0, 2), (0, 3), (1, 4), 2, 0, 3)
        H = [x for x in E if not (set(x) & {2, 3, 4})]
        Y = Y_core(n, H, 0, 1)
        diff = sp.expand(H2 - 2 * t ** 2 * (1 + t) ** 3 * Y ** 2)
        rows.append(dict(extra=[list(x) for x in extra],
                         kind=('eq' if diff == 0 else ('pos' if nonneg(diff) else 'NEG')),
                         diff=str(sp.factor(diff))))
    kinds = [r['kind'] for r in rows]
    print('[weak collar] instances=%d eq=%d pos=%d NEG=%d'
          % (len(rows), kinds.count('eq'), kinds.count('pos'), kinds.count('NEG')))
    for r in rows:
        if r['kind'] != 'eq':
            print('   extra=%-22s %s' % (r['extra'], r['diff'][:90]))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1786_collar_weak.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rows, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
