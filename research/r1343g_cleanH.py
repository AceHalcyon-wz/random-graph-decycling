# -*- coding: utf-8 -*-
"""
R1343-G -- the clean-H form of C11 and its cross-check gate.

THEOREM (candidate, cross-checked on 5 examples below).

Setup: H with marked a,b and two extra neighbours y1,y2 of g; write
  A1^(c), A2^(c), S^(c)   -- class sums over ALL H-forests w.r.t. centre c
                             (A1 = not(c~b), A2 = not(c~a), S = c|a|b)
  Z_H, Z^d_H              -- total H-forest sum, and a !~ b subclass
  tilde S, tilde P, tilde T_a, tilde T_b, tilde Z
                          -- class sums over H-forests with y1 !~ y2,
                             w.r.t. the MERGED block {y1,y2}:
                             tilde S = block | a | b ; tilde P = a~b, block sep;
                             tilde T_a = {block,a}|b ; tilde T_b = {block,b}|a ;
                             tilde Z = all such forests.

CLAIM:
  C11 = A1^(y1) A2^(y2) + A1^(y2) A2^(y1)
        + Z_H ( tilde S + 2 tilde P + tilde T_a + tilde T_b )
        - Z_H ( S^(y1) + S^(y2) )
        - tilde Z * Z^d_H

The (12)/transport part enters via the edge-insertion bijection
  {F' : y1y2 in F' forest of H+}  <->  {F0 : y1 !~ y2 forest of H},
coefficient basis (transport edge weight = 1).

Usage: python research/r1343g_cleanH.py
"""
import sys
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import build
from r1341l_second_coeff import Dg_poly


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


def ev(P, W):
    s = Fraction(0)
    for e, c in P.items():
        t = Fraction(c)
        for i, ex in enumerate(e):
            if ex:
                t *= W[i] ** ex
        s += t
    return s


def clean_H(n, H, g, a, b, y1, y2, wH):
    m = len(H)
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
    Zd = Fraction(0)
    for mask in range(1 << m):
        if not is_forest(n, H, mask):
            continue
        find = finder(n, H, mask)
        if find(a) == find(b):
            continue
        w = Fraction(1)
        for i in range(m):
            if mask >> i & 1:
                w *= wH[i]
        Zd += w
    tS = tP = tTa = tTb = tZ = Fraction(0)
    for mask in range(1 << m):
        if not is_forest(n, H, mask):
            continue
        find = finder(n, H, mask)
        if find(y1) == find(y2):
            continue
        w = Fraction(1)
        for i in range(m):
            if mask >> i & 1:
                w *= wH[i]
        ca, cb = find(a), find(b)
        yr1, yr2 = find(y1), find(y2)
        xa = (ca == yr1 or ca == yr2)
        xb = (cb == yr1 or cb == yr2)
        ab = (ca == cb)
        tZ += w
        if xa and xb:
            pass
        elif xa:
            tTa += w
        elif xb:
            tTb += w
        else:
            if ab:
                tP += w
            else:
                tS += w
    # engine C11
    Dg, _ = Dg_poly(n, H, g, a, b, [y1, y2])
    C11 = Fraction(0)
    for e, c in Dg.items():
        if e[m] == 1 and e[m + 1] == 1:
            t = Fraction(c)
            for i, ex in enumerate(e[:m]):
                if ex:
                    t *= wH[i] ** ex
            C11 += t
    pred = (A1a * A2b + A1b * A2a
            + Zh * (tS + 2 * tP + tTa + tTb)
            - Zh * (S1v + S2v) - tZ * Zd)
    return C11, pred


def main():
    cases = [
        ("C4", 5, [(1, 3), (3, 2), (2, 4), (4, 1)], 0, 1, 2, 3, 4,
         [Fraction(2), Fraction(3), Fraction(5), Fraction(7)]),
        ("iso", 5, [(1, 2)], 0, 1, 2, 3, 4, [Fraction(5)]),
        ("A", 5, [(1, 3), (2, 3), (3, 4)], 0, 1, 2, 3, 4,
         [Fraction(2), Fraction(3), Fraction(5)]),
        ("D", 5, [(3, 1), (3, 2), (3, 4)], 0, 1, 2, 3, 4,
         [Fraction(2), Fraction(3), Fraction(5)]),
        ("K4e", 5, [(1, 3), (3, 2), (2, 4), (4, 1), (1, 2)], 0, 1, 2, 3, 4,
         [Fraction(2), Fraction(3), Fraction(5), Fraction(7), Fraction(11)]),
    ]
    allok = True
    for (name, n, H, g, a, b, y1, y2, wH) in cases:
        C11, pred = clean_H(n, H, g, a, b, y1, y2, wH)
        ok = (C11 == pred)
        allok &= ok
        print(f"{name}: C11={C11} pred={pred} MATCH={ok}")
    print("ALL MATCH:", allok)


if __name__ == "__main__":
    main()
