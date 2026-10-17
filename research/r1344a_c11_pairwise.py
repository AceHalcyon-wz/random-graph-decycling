# -*- coding: utf-8 -*-
"""
R1344-A -- pairwise non-negativity test for C11 (clean-H form).

C11 = A1^(y1)A2^(y2) + A1^(y2)A2^(y1) + Z_H * Sigma_Z - Z_H * Sigma_S - Ztil * Zd_H
with Sigma_Z = tilde S + 2 tilde P + tilde Ta + tilde Tb   (= Ztil - tilde J).

Pairwise (double-forest) decomposition: for every pair (F1,F2) of H-forests
define the indicator bracket

  beta(F1,F2) =
      [F1 in A1^(y1)][F2 in A2^(y2)] + [F1 in A1^(y2)][F2 in A2^(y1)]
    + [F2 in Sigma_Z classes]                      (2x for tilde P)
    - [F2 in S^(y1) or S^(y2)]
    - [F1 in {y1!~y2}] * [F2 in {a!~b}]

If beta >= 0 for EVERY pair then C11 >= 0 coefficientwise (weight-preserving).

Usage: python research/r1344a_c11_pairwise.py
"""
import sys
from fractions import Fraction
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")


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


def finder(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            ru, rv = find(u), find(v)
            if ru != rv:
                par[ru] = rv
    return find


def classdata(n, H, centre, a, b, F):
    """return (A1?,A2?,S?) for forest F w.r.t. centre."""
    find = finder(n, H, F)
    cc, ca, cb = find(centre), find(a), find(b)
    xa, xb, ab = cc == ca, cc == cb, ca == cb
    if xa and xb:
        return (0, 0, 0)
    if xa:
        return (1, 0, 0)
    if xb:
        return (0, 1, 0)
    return (1, 1, 1 if not ab else 0)


def classdata_tilde(n, H, y1, y2, a, b, F):
    """Sigma_Z membership: y1!~y2 and class of merged block in {S,2P,Ta,Tb}."""
    find = finder(n, H, F)
    if find(y1) == find(y2):
        return 0
    ca, cb = find(a), find(b)
    yr1, yr2 = find(y1), find(y2)
    xa = (ca == yr1 or ca == yr2)
    xb = (cb == yr1 or cb == yr2)
    ab = (ca == cb)
    if xa and xb:
        return 0            # J
    if xa:
        return 1            # Ta
    if xb:
        return 1            # Tb
    if ab:
        return 2            # P (counted twice)
    return 1                # S


def test_case(name, n, H, g, a, b, y1, y2):
    m = len(H)
    forests = [F for F in range(1 << m) if is_forest(n, H, F)]
    tot = nneg = 0
    minb = None
    worst = None
    for F1 in forests:
        c1y1 = classdata(n, H, y1, a, b, F1)
        c1y2 = classdata(n, H, y2, a, b, F1)
        f1_ys = (finder(n, H, F1)(y1) != finder(n, H, F1)(y2))
        for F2 in forests:
            c2y1 = classdata(n, H, y1, a, b, F2)
            c2y2 = classdata(n, H, y2, a, b, F2)
            sig = classdata_tilde(n, H, y1, y2, a, b, F2)
            f2_ab = (finder(n, H, F2)(a) != finder(n, H, F2)(b))
            beta = (c1y1[0] * c2y2[1] + c1y2[0] * c2y1[1]
                    + sig
                    - (c2y1[2] + c2y2[2])
                    - (1 if f1_ys else 0) * (1 if f2_ab else 0))
            tot += 1
            if beta < 0:
                nneg += 1
                if minb is None or beta < minb:
                    minb = beta
                    worst = (F1, F2, c1y1, c1y2, c2y1, c2y2, sig, f1_ys, f2_ab)
    print(f"{name}: pairs={tot} negative={nneg} min_beta={minb}")
    if worst:
        print("   worst:", worst)
    return tot, nneg


def main():
    test_case("C4", 5, [(1, 3), (3, 2), (2, 4), (4, 1)], 0, 1, 2, 3, 4)
    test_case("iso", 5, [(1, 2)], 0, 1, 2, 3, 4)
    test_case("A", 5, [(1, 3), (2, 3), (3, 4)], 0, 1, 2, 3, 4)
    test_case("D", 5, [(3, 1), (3, 2), (3, 4)], 0, 1, 2, 3, 4)
    test_case("K4e", 5, [(1, 3), (3, 2), (2, 4), (4, 1), (1, 2)], 0, 1, 2, 3, 4)


if __name__ == "__main__":
    main()
