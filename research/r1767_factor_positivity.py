# -*- coding: utf-8 -*-
"""R1767: factor-wise coefficient positivity of the adjacent-pair Delta.

Question: is every irreducible factor of Delta_ef(t) (over Q, after making the
leading coefficient positive) coefficient-nonnegative?  If yes, then Delta is a
product of coefficient-nonnegative polynomials, hence Delta >= 0 coefficientwise
(coefficient-level Kahn) -- a *constructive* route, stronger than the bare
inequality and compatible with the 'exact identity' doctrine (O1)/(O2).

The script samples structured families and random graphs, factors Delta with
sympy and records (i) how many pairs pass, (ii) any irreducible factor with a
negative coefficient, (iii) the multiset of recurring factors.

usage: python research/r1767_factor_positivity.py [npairs_per_graph] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
from collections import Counter
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1765_cycle_background import delta_poly  # noqa: E402

t = sp.symbols('t')


def factor_signs(poly):
    out = []
    for f, m in sp.factor_list(poly)[1]:
        co = sp.Poly(f, t).all_coeffs()
        if co[0] < 0:
            co = [-c for c in co]
        out.append((sp.expand(f), m, all(c >= 0 for c in co)))
    return out


def main():
    npairs = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    rng = random.Random(seed)
    fams = [('K4', 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
            ('K5', 5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
            ('K6', 6, [(i, j) for i in range(6) for j in range(i + 1, 6)]),
            ('K33', 6, [(i, j) for i in range(3) for j in range(3, 6)]),
            ('K44', 8, [(i, j) for i in range(4) for j in range(4, 8)]),
            ('W4', 5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (2, 3), (2, 4)]),
            ('W5', 6, [(0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3), (2, 3),
                       (3, 4), (3, 5), (4, 5)]),
            ('Petersen', 10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6),
                              (2, 7), (3, 8), (4, 9), (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]),
            ('Q3', 8, [(i, i ^ 1) for i in range(8)] + [(i, i ^ 2) for i in range(8)] +
             [(i, i ^ 4) for i in range(8)]),
            ('C6+c3', 6, [(i, (i + 1) % 6) for i in range(6)] + [(0, 3), (1, 4), (2, 5)])]
    for n in (8, 9, 10, 11):
        for m in (n + 2, n + 4, 2 * n):
            fams.append(('rand%d_%d' % (n, m), n, A.random_graph(n, m, rng)))
    rep = dict(total=0, ok=0, bad=0, fails=[], factors=Counter(), multi=0)
    for (tag, n, E) in fams:
        pairs = [(e, f) for e in range(len(E)) for f in range(e + 1, len(E))
                 if A.orient(E, e, f) is not None]
        rng.shuffle(pairs)
        for (e, f) in pairs[:npairs]:
            dt = delta_poly(n, E, e, f)
            if sp.Poly(dt, t).is_zero:
                continue
            fs = factor_signs(dt)
            rep['total'] += 1
            bad = [(str(ff), mm) for (ff, mm, okk) in fs if not okk]
            if bad:
                rep['bad'] += 1
                if len(rep['fails']) < 6:
                    rep['fails'].append(dict(tag=tag, n=n, e=e, f=f,
                                             factored=str(sp.factor(dt)), bad=bad))
            else:
                rep['ok'] += 1
            for (ff, mm, okk) in fs:
                if sp.Poly(ff, t).degree() >= 2:
                    rep['factors'][str(ff)] += 1
            if any(mm >= 2 for (_, mm, _) in fs):
                rep['multi'] += 1
    rep['factors'] = rep['factors'].most_common(12)
    print('[FACTOR POSITIVITY] total=%d ok=%d bad=%d  (with repeated factor: %d)'
          % (rep['total'], rep['ok'], rep['bad'], rep['multi']))
    print('  most common factors:', rep['factors'])
    for x in rep['fails']:
        print('  FAIL', x['tag'], x['bad'])
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1767_factor_positivity.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
