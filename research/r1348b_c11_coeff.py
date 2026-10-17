# -*- coding: utf-8 -*-
"""
R1348-B -- coefficientwise anatomy of  C11 = A + B.

A = A1^(y1) A2^(y2) + A1^(y2) A2^(y1) - Z_H (S^(y1)+S^(y2))       [all on H]
B = Z_H (S~ + 2P~ + Ta~ + Tb~) - Z~ Z^d_H                          [y1!~y2 sector,
                                                                    merged block]

Known: C11 (the (1,1)-key of D_g) is coefficientwise >= 0 on n<=6 full
enumeration (140616 cfg).  B alone CAN be negative in VALUE; question:
where do the negative COEFFICIENTS live (A? B? both?) and how do they
cancel in C11?

This prints, per configuration:
  neg-coeff counts and min coefficient of  A, B, C11 = A+B (poly in H
  edge weights), the engine C11 as cross-check, and the overlap of the
  negative supports of A and B.

Usage: python research/r1348b_c11_coeff.py exh 6
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, padd, psub, pmulpoly, monom, build
from r1341l_second_coeff import Dg_poly


def poly_neg_check(P):
    negs = [(e, c) for e, c in P.items() if c < 0]
    mn = min(P.values()) if P else 0
    return len(negs), mn, negs[:3]


def anatomy(n, H, g, a, b, y1, y2):
    m = len(H)
    S1, Ta1, Tb1, P1, J1, Z1 = build(n, H, y1, a, b)
    S2, Ta2, Tb2, P2, J2, Z2 = build(n, H, y2, a, b)
    A1a = dict(S1)
    for src in (Ta1, P1):
        for e, c in src.items():
            padd(A1a, e, c)
    A2a = dict(S1)
    for src in (Tb1, P1):
        for e, c in src.items():
            padd(A2a, e, c)
    A1b = dict(S2)
    for src in (Ta2, P2):
        for e, c in src.items():
            padd(A1b, e, c)
    A2b = dict(S2)
    for src in (Tb2, P2):
        for e, c in src.items():
            padd(A2b, e, c)
    # A = A1a*A2b + A1b*A2a - Z1*(S1+S2)
    t1 = pmulpoly(A1a, A2b)
    t2 = pmulpoly(A1b, A2a)
    t3 = pmulpoly(Z1, _padd_copy(S1, S2))
    A = dadd(psub(t1, t3), t2)
    # B over the y1!~y2 sector
    tS = {}
    tP = {}
    tTa = {}
    tTb = {}
    tZ = {}
    for mask in forests(n, H):
        find = comps(n, H, mask)
        if find(y1) == find(y2):
            continue
        e = monom(m, mask)
        ca, cb = find(a), find(b)
        yr1 = find(y1)
        xa = (ca == yr1 or ca == find(y2))
        xb = (cb == yr1 or cb == find(y2))
        ab = (ca == cb)
        padd(tZ, e)
        if xa and xb:
            pass
        elif xa:
            padd(tTa, e)
        elif xb:
            padd(tTb, e)
        elif ab:
            padd(tP, e)
        else:
            padd(tS, e)
    Ssum = _padd_copy(tS, tP)
    Ssum = _padd_copy(Ssum, tTa)
    Ssum = _padd_copy(Ssum, tTb)
    Ssum2 = _padd_copy(tP, Ssum)  # S~ + 2P~ + Ta~ + Tb~
    B1 = pmulpoly(Z1, Ssum2)
    # Z^d_H
    Zd = {}
    for mask in forests(n, H):
        find = comps(n, H, mask)
        if find(a) == find(b):
            continue
        padd(Zd, monom(m, mask))
    B2 = pmulpoly(tZ, Zd)
    B = psub(B1, B2)
    C = dadd(dict(A), dict(B))
    # engine C11
    Dg, _ = Dg_poly(n, H, g, a, b, [y1, y2])
    eng = {}
    for e, c in Dg.items():
        if e[m] == 1 and e[m + 1] == 1:
            padd(eng, e[:m], c)
    Cn = {e: c for e, c in C.items() if c != 0}
    en = {e: c for e, c in eng.items() if c != 0}
    match = (Cn == en)
    return A, B, C, eng, match


def _padd_copy(P, Q):
    R = dict(P)
    for e, c in Q.items():
        padd(R, e, c)
    return R


def dadd(P, Q):
    return _padd_copy(P, Q)


def mode_exh(nmax=5, seed=43):
    rnd = random.Random(seed)
    agg = Counter()
    for n in range(5, nmax + 1):
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            if len(rest) < 4:
                continue
            allp = list(itertools.combinations(range(n), 2))
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for mm in range(1, min(7, len(free)) + 1):
                for eset in itertools.combinations(free, mm):
                    if mm >= 6 and rnd.random() > 0.4:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        try:
                            A, B, C, eng, match = anatomy(
                                n, list(eset), g, a, b, y1, y2)
                        except Exception:               # noqa: BLE001
                            agg["exc"] += 1
                            continue
                        agg["cfg"] += 1
                        agg["match" if match else "MISMATCH"] += 1
                        nA, mnA, _ = poly_neg_check(A)
                        nB, mnB, _ = poly_neg_check(B)
                        nC, mnC, _ = poly_neg_check(C)
                        if nA:
                            agg["A_neg"] += 1
                        if nB:
                            agg["B_neg"] += 1
                        if nC:
                            agg["C_neg"] += 1
                            if agg["C_neg"] <= 5:
                                print("C11 NEG!", n, eset,
                                      (g, a, b, y1, y2), nC, mnC)
                        if nA == 0:
                            agg["A_allpos"] += 1
        print(f"[anat] n={n} done: {dict(agg)}", flush=True)
    print("== anatomy summary ==", dict(agg), flush=True)
    return agg


if __name__ == "__main__":
    nmax = int(sys.argv[-1]) if len(sys.argv) > 1 else 5
    mode_exh(nmax)
