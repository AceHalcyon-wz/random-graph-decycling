# -*- coding: utf-8 -*-
"""
R1341-N -- test the K-2 lemma:

    (1/2) d^2 D_g / d d_y^2  ==  D_y(N - g)      for every y in M
    (independent of the other d_{y'} and of d_y),

plus: D_g has NO monomial with an exponent >= 3 in any single d_y
(per-variable quadraticity), and all coefficients are coefficientwise >= 0.

Usage: python research/r1341n_k2_test.py exh 5
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly, split_coeff
from r1341b_level3_lowerbound import D_poly


def check_config(n, eset, g, a, b, ys):
    Dg, mH = Dg_poly(n, list(eset), g, a, b, ys)
    parts = split_coeff(Dg, mH)
    out = {}
    # per-variable quadraticity: no key has an entry >= 3
    quad_ok = True
    for key, P in parts.items():
        for i, e in enumerate(key):
            if e >= 3:
                quad_ok = False
    out['quadratic'] = quad_ok
    # negative coefficients anywhere:
    neg_any = any(c < 0 for P in parts.values() for c in P.values())
    out['no_neg'] = not neg_any
    # K-2 for y1: C_{2 e1} must equal D_{y1}(H)
    C20 = {}
    Dy1 = D_poly(n, list(eset), ys[0], a, b)
    # aggregate C_{2 e1} over all keys with first extra-coord = 2
    agg = {}
    for key, P in parts.items():
        if key[0] == 2:
            # other coords must be 0 for K-2 exactness check
            if all(x == 0 for x in key[1:]):
                for e, c in P.items():
                    agg[e] = agg.get(e, 0) + c
            else:
                out['extra_key_nonzero'] = True
    out['K2_y1'] = (agg == Dy1)
    # K-2 for y2
    C02 = {}
    Dy2 = D_poly(n, list(eset), ys[1], a, b)
    agg2 = {}
    for key, P in parts.items():
        if key[1] == 2 and all(x == 0 for x in key[:1]):
            for e, c in P.items():
                agg2[e] = agg2.get(e, 0) + c
    out['K2_y2'] = (agg2 == Dy2)
    return out


def mode_exh(nmax=5, seed=23):
    rnd = random.Random(seed)
    stat = Counter()
    fails = []
    for n in range(4, nmax + 1):
        allp = list(itertools.combinations(range(n), 2))
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            if len(rest) < 4:
                continue
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for m in range(1, min(7, len(free)) + 1):
                for eset in itertools.combinations(free, m):
                    if m >= 6 and rnd.random() > 0.4:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        out = check_config(n, list(eset), g, a, b, [y1, y2])
                        for k in ('quadratic', 'no_neg', 'K2_y1', 'K2_y2'):
                            stat[(k, out[k])] += 1
                        if not (out['quadratic'] and out['no_neg']
                                and out['K2_y1'] and out['K2_y2']):
                            if len(fails) < 6:
                                fails.append((n, eset, (g, a, b, y1, y2), out))
    for k in sorted(stat, key=str):
        print(k, stat[k])
    for f in fails:
        print("FAIL:", f)
    return stat


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
