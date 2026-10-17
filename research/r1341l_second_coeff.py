# -*- coding: utf-8 -*-
"""
R1341-L -- coefficientwise sign test for the general expansion of D_g in the
extra-edge weights d_y = w(gy),  M = {y_1,..,y_k},  (k = 2 first).

D_g = sum_{alpha in {0,1,2}^M} (prod d_y^{alpha_y}) C_alpha(H)

C_00 = Z Z^c >= 0                       (|M|=0 case, PROVED)
C_{e_y} = 2 Z II_y >= 0                 (linear, from |M|=1 case, PROVED)
C_{2 e_y} = D_y(H) >= 0                 (pure quadratic, duality + induction)
C_{e_y + e_y'} = ???                    (mixed quadratic: the remaining object)

This script tests whether every C_alpha is coefficientwise >= 0 (in the
H-edge weights).  Enumerate small graphs; exact integer polynomial arithmetic.

Usage: python research/r1341l_second_coeff.py exh 5
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, padd, psub, pmulpoly, monom


def Dg_poly(n, H_edges, g, a, b, ylist):
    """D_g as polynomial dict with coordinates: H-edges then g-edges."""
    mH = len(H_edges)
    mG = len(ylist)
    m = mH + mG
    edges = list(H_edges) + [(g, y) for y in ylist]
    S, Ta, Tb, P, J = {}, {}, {}, {}, {}   # NB: separate dicts (shared-object trap!)
    for mask in forests(n, edges):
        find = comps(n, edges, mask)
        e = monom(m, mask)
        cg, ca, cb = find(g), find(a), find(b)
        gab, gbb, abb = cg == ca, cg == cb, ca == cb
        if gab and gbb:
            padd(J, e)
        elif gab:
            padd(Ta, e)
        elif gbb:
            padd(Tb, e)
        elif abb:
            padd(P, e)
        else:
            padd(S, e)
    Z = dict(S)
    for src in (Ta, Tb, P, J):
        for e, c in src.items():
            padd(Z, e, c)
    A1 = dict(S)
    for src in (P, Tb):
        for e, c in src.items():
            padd(A1, e, c)
    A2 = dict(S)
    for src in (P, Ta):
        for e, c in src.items():
            padd(A2, e, c)
    return psub(pmulpoly(A1, A2), pmulpoly(Z, S)), mH


def split_coeff(P, mH, k=2):
    """split polynomial dict by the last k coordinates (d-exponents)"""
    out = {}
    for e, c in P.items():
        key = e[mH:]
        out.setdefault(key, {})[e[:mH]] = c
    return out


def mode_exh(nmax=5, seed=17, need_two=True):
    rnd = random.Random(seed)
    stat = Counter()
    worst = []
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
                        Dg, mH = Dg_poly(n, list(eset), g, a, b, [y1, y2])
                        parts = split_coeff(Dg, mH)
                        for key in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1),
                                    (0, 2), (2, 1), (1, 2), (2, 2)]:
                            P = parts.get(key, {})
                            # normalise: P may not be a dict of coeffs only;
                            # it maps exponent-tuple (on H edges) -> coefficient
                            neg = [c for c in P.values() if c < 0]
                            if neg:
                                stat[("NEG", key)] += 1
                                if key == (1, 1) and len(worst) < 5:
                                    worst.append((n, eset, (g, a, b, y1, y2), min(neg)))
                            else:
                                stat[("ok", key)] += 1
    for key in sorted(stat):
        print(key, stat[key])
    for w in worst:
        print("WORST C11:", w)
    return stat


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
