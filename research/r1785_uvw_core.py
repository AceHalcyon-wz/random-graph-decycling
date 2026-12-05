# -*- coding: utf-8 -*-
"""R1785: the 4-cycle-collar theorem (general core).

Configuration: distinct s,t,a,b,c0 with
    e = sa, f = sb, g = t c0,
    a,b adjacent to both s and t,  c0 adjacent to s and t only (leaf in E0') .
Let H = G - {a,b,c0} (contains s,t; arbitrary edges).  Then

    (H2)(G,g) = 2 t^2 (1+t)^3 * Y_H^2 ,
    Y_H = sum over forests F of H with s≁t in F of t^{|F|}   (>= 0 coeffwise).

Consequences:
  * (H2) >= 0 for every graph containing this collar (any core H, dense or not);
  * the identity is universal in the core's type counts (X cancels identically);
  * the collar is *needed*: extra edges at c0 or a single common neighbour break it.

usage: python research/r1785_uvw_core.py
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as Ao  # noqa: E402
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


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


def h2_of(n, E, e, f, g, u, v, w):
    E = [tuple(sorted(x)) for x in E]
    E0 = [x for x in E if x not in (e, f, g)]
    z, uu = type_polys(n, E0, u, v, w, extra=g)
    return sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])


def collar(n, core, extra_c0=()):
    """G = core + 4-cycle s-a-t-b-s + leaf path s-c0 (g = t-c0)."""
    E = list(core) + [(0, 2), (0, 3), (1, 2), (1, 3), (0, 4), (1, 4)]
    E += list(extra_c0)
    return [tuple(sorted(x)) for x in E]


def main():
    rng = random.Random(23)
    rows = []
    # structured cores
    cores = {
        'empty': [],
        'st': [(0, 1)],
        'path2': [(0, 5), (5, 1)],
        'K4': [(0, 1), (0, 5), (0, 6), (1, 5), (1, 6), (5, 6)],
        'K23': [(0, 5), (0, 6), (0, 7), (1, 5), (1, 6), (1, 7)],
    }
    n = 9
    corev = [5, 6, 7, 8]
    for i in range(6):
        ce = [(x, y) for idx, x in enumerate(corev) for y in corev[idx + 1:]
              if rng.random() < 0.5]
        ce += [(0, v) for v in corev if rng.random() < 0.5]
        ce += [(1, v) for v in corev if rng.random() < 0.5]
        cores['rand%d' % i] = ce
    for name, core in cores.items():
        E = collar(n, core)
        H2 = h2_of(n, E, (0, 2), (0, 3), (1, 4), 2, 0, 3)
        Y = Y_core(n, core)
        pred = 2 * t ** 2 * (1 + t) ** 3 * Y ** 2
        ok = sp.expand(H2 - pred) == 0
        rows.append(dict(core=name, m=len(core), ok=ok,
                         Y=str(sp.factor(Y))))
    print('[collar theorem]')
    for r in rows:
        print('  %-6s m=%2d ok=%s  Y=%s' % (r['core'], r['m'], r['ok'], r['Y']))

    # necessity witnesses
    wit = {}
    # (A) c0 has an extra edge into the core: leaf condition broken
    E = collar(n, [(0, 5), (5, 1), (5, 6)], extra_c0=[(4, 5)])
    H2 = h2_of(n, E, (0, 2), (0, 3), (1, 4), 2, 0, 3)
    Y = Y_core(n, [(0, 5), (5, 1), (5, 6)])
    wit['extra_edge_at_c0'] = str(sp.factor(sp.expand(H2 - 2 * t ** 2 * (1 + t) ** 3 * Y ** 2)))
    # (B) only one common neighbour of s,t (drop b)
    E = [(0, 2), (0, 3), (1, 2), (0, 4), (1, 4), (0, 5), (5, 1)]
    H2 = h2_of(n, E, (0, 2), (0, 3), (1, 4), 2, 0, 3)
    Y = Y_core(n, [(0, 5), (5, 1)])
    wit['single_common_nbr'] = str(sp.factor(sp.expand(H2 - 2 * t ** 2 * (1 + t) ** 3 * Y ** 2)))
    print('[necessity] extra edge at c0 -> residual', wit['extra_edge_at_c0'])
    print('[necessity] one common nbr   -> residual', wit['single_common_nbr'])

    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1785_uvw_core.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(dict(rows=rows, witness=wit), indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
