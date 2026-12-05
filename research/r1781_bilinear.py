# -*- coding: utf-8 -*-
"""R1781: gate of the bilinear type formula for (H2) and the two type differences.

Identity (R1779-A), E0'=E0-g, unprimed = E0'-types, primed h = H'-types:
 (H2) = A(Eh-Dh) + Ah(E-D) + B(B'h+Eh) + Bh(B'+E) + B'Eh + B'h E + 2 E Eh.

usage: python research/r1781_bilinear.py [ntrials] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as Ao  # noqa: E402
from r1773_increment import type_polys  # noqa: E402
from r1779_refined_h2 import forest_scan  # noqa: E402

t = sp.symbols('t')
TYPES = ['A', 'B', 'Bp', 'E', 'D']


def bilinear_check(n, E, ii, jj, kk, u, v, w):
    g = E[kk]
    E0 = [E[m] for m in range(len(E)) if m not in (ii, jj, kk)]
    z, uu = type_polys(n, E0, u, v, w, extra=g)
    H2 = sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])
    cnt, cw2 = forest_scan(n, E0, u, v, w, g[0], g[1])
    Hp = {q: sum(cf for (a, b), cf in cw2.items() if b == q) for q in TYPES}
    A, B, Bp, E_, D = (cnt[q] for q in TYPES)
    Ah, Bh, Bph, Eh, Dh = (Hp[q] for q in TYPES)
    expr = (A * (Eh - Dh) + Ah * (E_ - D) + B * (Bph + Eh)
            + Bh * (Bp + E_) + Bp * Eh + Bph * E_ + 2 * E_ * Eh)
    return sp.expand(H2 - expr), sp.expand(E_ - D), sp.expand(Eh - Dh)


def scan(n, E, rep, diffs):
    E = [tuple(sorted(x)) for x in E]
    if len(set(E)) != len(E) or any(x == y for x, y in E):
        return
    for i in range(len(E)):
        for j in range(i + 1, len(E)):
            o = Ao.orient(E, i, j)
            if o is None:
                continue
            u, v, w, _ = o
            for k in range(len(E)):
                if k in (i, j):
                    continue
                if E[k][0] in (u, v, w) or E[k][1] in (u, v, w):
                    continue
                d, dED, dEhDh = bilinear_check(n, E, i, j, k, u, v, w)
                rep['total'] += 1
                rep['ok' if d == 0 else 'bad'] += 1
                key = '%s;%s;%s' % (E[i], E[j], E[k])
                if key not in diffs:
                    diffs[key] = [str(sp.factor(dED)), str(sp.factor(dEhDh))]


def main():
    ntrials = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 11
    rng = random.Random(seed)
    rep = dict(total=0, ok=0, bad=0)
    diffs = {}
    graphs = [
        (5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)]),
        (6, [(0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3), (1, 4), (1, 5)]),
        (8, [(0, 2), (2, 3), (0, 4), (1, 4), (1, 5), (5, 1), (0, 6), (1, 6)]),
        (9, [(0, 2), (2, 3), (0, 4), (4, 5), (1, 5), (1, 6), (6, 7), (7, 1), (0, 8), (8, 1)]),
    ]
    for _ in range(ntrials):
        n = rng.randint(5, 7)
        graphs.append((n, Ao.random_graph(n, rng.randint(n, 2 * n), rng)))
    for (n, E) in graphs:
        scan(n, E, rep, diffs)
    print('[bilinear] ok=%d bad=%d of %d' % (rep['ok'], rep['bad'], rep['total']))
    print('K24 diffs:', {k: v for k, v in list(diffs.items())[:2]})
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1781_bilinear.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(
        dict(gate=rep, diffs=diffs), indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
