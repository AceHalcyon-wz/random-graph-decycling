# -*- coding: utf-8 -*-
"""
R1344-B -- mass test of the candidate lemma

  A_cross := A1^(y1) A2^(y2) + A1^(y2) A2^(y1) - Z_H ( S^(y1) + S^(y2) )  >= 0

where all class sums are over H-forests w.r.t. the respective centre.
Random positive rational weights; enumerate small configs.

If A_cross >= 0 universally, then C11 >= 0 reduces to
    Z_H * Sigma_Z - Ztil * Zd_H  >=  -A_cross
(the B-deficit absorption).

Usage: python research/r1344b_across.py exh 5
"""
import sys
import itertools
import random
from collections import Counter
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import build


def is_forest(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            ru, rv = find(u), find(v)
            if ru == rv:
                return False
            par[ru] = rv
    return True


def ev(P, W):
    s = Fraction(0)
    for e, c in P.items():
        t = Fraction(c)
        for i, ex in enumerate(e):
            if ex:
                t *= W[i] ** ex
        s += t
    return s


def across_check(n, H, a, b, y1, y2, wH):
    out1 = build(n, H, y1, a, b)
    out2 = build(n, H, y2, a, b)
    S1, Ta1, Tb1, P1, J1, Z1 = out1
    S2, Ta2, Tb2, P2, J2, Z2 = out2
    A1a = ev(S1, wH) + ev(Ta1, wH) + ev(P1, wH)
    A2a = ev(S1, wH) + ev(Tb1, wH) + ev(P1, wH)
    A1b = ev(S2, wH) + ev(Ta2, wH) + ev(P2, wH)
    A2b = ev(S2, wH) + ev(Tb2, wH) + ev(P2, wH)
    S1v = ev(S1, wH)
    S2v = ev(S2, wH)
    Zh = ev(Z1, wH)
    return A1a * A2b + A1b * A2a - Zh * (S1v + S2v)


def mode_exh(nmax=5, seed=61):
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
                        wH = [Fraction(rnd.randint(1, 9)) for _ in range(m)]
                        val = across_check(n, list(eset), a, b, y1, y2, wH)
                        stat['configs'] += 1
                        if val < 0:
                            stat['NEG'] += 1
                            if len(fails) < 8:
                                fails.append((n, eset, (a, b, y1, y2), val))
    for k in sorted(stat, key=str):
        print(k, stat[k])
    for f in fails:
        print("NEG:", f)
    return stat


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
