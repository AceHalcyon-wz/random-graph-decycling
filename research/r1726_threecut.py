# -*- coding: utf-8 -*-
"""R1726: 3-vertex-cut experiment for the disjoint-pair Kahn difference.

After R1725 the hard core of Kahn k=2 is 3-connected graphs (1-cuts and 2-cuts
are closed).  The next natural question: does a *3-cut* separating e from f also
give  Delta_ef >= 0  (coefficientwise)?  If yes the core would shrink to
"essentially 4-connected" (Tutte).  This script tests that, and also whether the
value factorises as a product of two one-sided nonneg quantities (it should not:
the 3-cut has 5 connectivity patterns, so the bilinear form is 5x5).

Also records Delta >=_coeff 0 for the three standard 3-connected test graphs
K5, K3,3, Petersen over all edge pairs.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1725_final import zS_poly, ptrim, piece, A_of
from r1725a_twocut import pmul, psub, ev

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def delta(n, edges, e, f):
    return psub(pmul(zS_poly(n, edges, (f,), (e,)), zS_poly(n, edges, (e,), (f,))),
                pmul(zS_poly(n, edges, (e, f)), zS_poly(n, edges, (), (e, f))))


def rand_conn(n, m, rng):
    es = [(i, i + 1) for i in range(n - 1)]
    while len(es) < m:
        u, v = rng.randrange(n), rng.randrange(n)
        if u != v:
            es.append((min(u, v), max(u, v)))
    return es


def three_cut(rng, trials=40):
    bad = cnt = 0
    negcoef = 0
    for _ in range(trials):
        nH, nM = rng.randint(5, 6), rng.randint(4, 5)
        # H on 0..nH-1 with the cut vertices 0,1,2 used
        EH = rand_conn(nH, rng.randint(nH, min(nH + 1, 8)), rng)
        EM = rand_conn(nM, rng.randint(nM, min(nM + 1, 7)), rng)
        remap = {0: 0, 1: 1, 2: 2}
        for v in range(3, nM):
            remap[v] = nH + v - 3
        nN = nH + max(0, nM - 3)
        EN = list(EH) + [(remap[u], remap[v]) for (u, v) in EM]
        if len(EN) > 13:
            continue
        # pick e in H, f in M so that {0,1,2} separates them
        e = rng.randrange(len(EH))
        fl = rng.randrange(len(EM))
        f = len(EH) + fl
        D = ptrim(delta(nN, EN, e, f))
        cnt += 1
        if any(c < 0 for c in D):
            negcoef += 1
            print(' 3-cut NEG COEFF nH=%d nM=%d e=%d f=%d  D=%s'
                  % (nH, nM, e, f, D))
        # value check
        for tv in (Fraction(1), Fraction(2)):
            if ev(D, tv) < 0:
                print(' 3-cut NEG VALUE', nH, nM, e, f, tv, ev(D, tv))
                bad += 1
    print('3-cut straddling: %d cases, negative-coefficient cases %d, negative values %d'
          % (cnt, negcoef, bad))
    return dict(cnt=cnt, negcoef=negcoef, negval=bad)


def core_graphs():
    fam = {}
    fam['K5'] = (5, [(i, j) for i in range(5) for j in range(i + 1, 5)])
    fam['K33'] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    fam['Petersen'] = (10, [(i, (i + 1) % 5) for i in range(5)] + [(i, 5 + i) for i in range(5)]
                       + [(5 + i, 5 + (i + 2) % 5) for i in range(5)])
    rep = {}
    for name, (n, es) in fam.items():
        es = list(dict.fromkeys([tuple(sorted(e)) for e in es]))
        if len(es) > 15:
            rep[name] = 'skip (m>15)'
            continue
        negc = negv = pairs = 0
        for (e, f) in itertools.combinations(range(len(es)), 2):
            D = ptrim(delta(n, es, e, f))
            pairs += 1
            if any(c < 0 for c in D):
                negc += 1
            for tv in (Fraction(1), Fraction(2), Fraction(1, 2)):
                if ev(D, tv) < 0:
                    negv += 1
        rep[name] = dict(pairs=pairs, negcoef=negc, negval=negv)
        print('  %-9s pairs %3d ; coeff-neg %2d ; value-neg %d' % (name, pairs, negc, negv))
    return rep


def main():
    rng = random.Random(777)
    r1 = three_cut(rng)
    r2 = core_graphs()
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1726_threecut.json'), 'w', encoding='utf-8') as fh:
        json.dump(dict(three_cut=r1, core=r2), fh, indent=1, default=str)


if __name__ == '__main__':
    main()
