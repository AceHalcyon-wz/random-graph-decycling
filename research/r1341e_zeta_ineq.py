# -*- coding: utf-8 -*-
"""
R1341-E -- the combinatorial inequality behind the |M| = 1 case of monotonicity.

For a graph H (= N-g) with three marked vertices a, b, y define the forest
class-sums by the connectivity pattern on {a,b,y}:

    I   : a|b|y      (all separate)          II  : {a,b}|y
    III : {a,y}|b    IV : {b,y}|a            V   : {a,b,y}

CLAIM (coefficientwise):
    II*(I+II+III+IV) + III*IV - I*V  >=  0

This is exactly what is needed for  D_g(N) >= Zc(N-g)*Z(N-g)  when g has exactly
one neighbour outside {a,b} (equivalently: for the d -> infinity limit of the
monotonicity statement R1341-D).

Usage: python research/r1341e_zeta_ineq.py exh 6 7
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import (forests, comps, monom, padd, psub, pmulpoly)


def zeta(H_n, H_edges, a, b, y):
    """return (I,II,III,IV,V) polynomial dicts"""
    m = len(H_edges)
    Z = [dict() for _ in range(5)]
    for mask in forests(H_n, H_edges):
        find = comps(H_n, H_edges, mask)
        e = monom(m, mask)
        ca, cb, cy = find(a), find(b), find(y)
        ab, ay, by = ca == cb, ca == cy, cb == cy
        if ab and ay:
            idx = 4          # V  (a,b,y all together)
        elif ab:
            idx = 1          # II
        elif ay:
            idx = 2          # III
        elif by:
            idx = 3          # IV
        else:
            idx = 0          # I
        padd(Z[idx], e)
    return Z


def paddpoly(P, Q):
    R = dict(P)
    for e, c in Q.items():
        R[e] = R.get(e, 0) + c
        if R[e] == 0:
            del R[e]
    return R


def mode_exh(nmax=6, mmax=7, seed=5):
    rnd = random.Random(seed)
    tot = neg = 0
    worst = None
    for n in range(3, nmax + 1):
        allp = list(itertools.combinations(range(n), 2))
        for m in range(1, min(mmax, len(allp)) + 1):
            for eset in itertools.combinations(allp, m):
                if m >= 6 and rnd.random() > 0.35:
                    continue
                for a, b, y in itertools.permutations(range(n), 3):
                    if a > b:
                        continue
                    tot += 1
                    I, II, III, IV, V = zeta(n, list(eset), a, b, y)
                    S = paddpoly(paddpoly(I, II), paddpoly(III, IV))
                    lhs = paddpoly(pmulpoly(II, S), pmulpoly(III, IV))
                    R = psub(lhs, pmulpoly(I, V))
                    if R:
                        mn = min(R.values())
                        if mn < 0:
                            neg += 1
                            if worst is None or mn < worst[0]:
                                worst = (mn, n, list(eset), (a, b, y))
    print(f"zeta-ineq: {tot} configs (n<= {nmax}, m<= {mmax}), {neg} negative coefficients")
    if worst:
        print("   worst:", worst)
    return tot, neg


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "exh"
    a = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    b = int(sys.argv[3]) if len(sys.argv) > 3 else 7
    mode_exh(a, b)
