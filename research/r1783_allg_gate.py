# -*- coding: utf-8 -*-
"""R1783: (H2) >= 0 gate over ALL g in E0 (including g touching a terminal).

Rationale: the bijection u_X = z_X(H') only needs F+g acyclic; the type of the
three terminals in H' equals their type in F+g even when g is incident to u/v/w.
usage: python research/r1783_allg_gate.py [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as Ao  # noqa: E402
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


def nonneg(p, D=40):
    P = sp.Poly(sp.expand(p), t) if sp.expand(p) != 0 else None
    return all((P.coeff_monomial(t ** k) if P is not None else 0) >= 0 for k in range(D))


def h2(n, E0, u, v, w, g):
    z, uu = type_polys(n, E0, u, v, w, extra=g)
    return sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    rng = random.Random(seed)
    graphs = [
        (5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)]),
        (6, [(0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3), (1, 4), (1, 5)]),
        (7, [(0, 2), (2, 3), (1, 3), (0, 4), (1, 4), (0, 5), (1, 5), (0, 6), (1, 6)]),
    ]
    for _ in range(6):
        n = rng.randint(5, 7)
        graphs.append((n, Ao.random_graph(n, rng.randint(n, 2 * n), rng)))
    rep = dict(total=0, ok=0, bad=0, by_kind=dict(touch=0, touch_ok=0, clean=0, clean_ok=0))
    fails = []
    for (n, E) in graphs:
        E = [tuple(sorted(x)) for x in E]
        if len(set(E)) != len(E) or any(x == y for x, y in E):
            continue
        pairs = [(i, j) for i in range(len(E)) for j in range(i + 1, len(E))
                 if Ao.orient(E, i, j)]
        for (i, j) in pairs:
            u, v, w, _ = Ao.orient(E, i, j)
            for k in range(len(E)):
                if k in (i, j):
                    continue
                g = E[k]
                E0 = [E[m] for m in range(len(E)) if m not in (i, j, k)]
                val = h2(n, E0, u, v, w, g)
                rep['total'] += 1
                okv = nonneg(val)
                rep['ok' if okv else 'bad'] += 1
                touch = g[0] in (u, v, w) or g[1] in (u, v, w)
                key = 'touch' if touch else 'clean'
                rep['by_kind'][key] += 1
                if okv:
                    rep['by_kind'][key + '_ok'] += 1
                elif len(fails) < 4:
                    fails.append(dict(n=n, e=E[i], f=E[j], g=g, val=str(sp.factor(val))))
    print('[all-g gate] ok=%d bad=%d of %d | touch %d/%d, clean %d/%d'
          % (rep['ok'], rep['bad'], rep['total'],
             rep['by_kind']['touch_ok'], rep['by_kind']['touch'],
             rep['by_kind']['clean_ok'], rep['by_kind']['clean']))
    rep['fails'] = fails
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1783_allg_gate.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
