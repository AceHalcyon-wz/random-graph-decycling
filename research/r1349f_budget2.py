# -*- coding: utf-8 -*-
"""
R1349-F -- five-term coefficientwise budget of C11.

Exact decomposition (all polynomial identities on H):
  A   = X2Y1 + X1Y2 + Z(P1+P2) - Z(J1+J2)
  B   = Z(St~+2Pt~+Tat~+Tbt~) - Zt*Zd
  C11 = A + B
      = [X2Y1+X1Y2]  +  [Z(P1+P2)]  +  [Z(St~+2Pt~+Tat~+Tbt~)]
        - [Z(J1+J2)]  -  [Zt*Zd]
Report coefficientwise signs of the two signed groups
  s1 := Z(St~+2Pt~+Tat~+Tbt~) - Z(J1+J2)
  s2 := X2Y1+X1Y2+Z(P1+P2) - Zt*Zd
and the tight cases of s2 (negative spots) and of s1.

Usage: python research/r1349f_budget2.py 5 300
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, padd, psub, pmulpoly, monom, build


def norm(P):
    return {e: c for e, c in P.items() if c != 0}


def dadd(P, Q):
    R = dict(P)
    for e, c in Q.items():
        padd(R, e, c)
    return R


def build_parts(n, H, g, a, b, y1, y2):
    m = len(H)
    S1, Ta1, Tb1, P1c, J1, Z1 = build(n, H, y1, a, b)
    S2, Ta2, Tb2, P2c, J2, _ = build(n, H, y2, a, b)
    X1 = dadd(dict(Tb1), dict(J1))
    Y1 = dadd(dict(Ta1), dict(J1))
    X2 = dadd(dict(Tb2), dict(J2))
    Y2 = dadd(dict(Ta2), dict(J2))
    PosA_cross = norm(dadd(pmulpoly(X2, Y1), pmulpoly(X1, Y2)))
    PosA_same = norm(pmulpoly(Z1, dadd(dict(P1c), dict(P2c))))
    NegA = norm(pmulpoly(Z1, dadd(dict(J1), dict(J2))))
    # B parts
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
        xa = (ca == find(y1) or ca == find(y2))
        xb = (cb == find(y1) or cb == find(y2))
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
    Ssum2 = dadd(tP, dadd(dadd(tS, tP), dadd(tTa, tTb)))
    PosB = norm(pmulpoly(Z1, Ssum2))
    Zd = {}
    for mask in forests(n, H):
        find = comps(n, H, mask)
        if find(a) == find(b):
            continue
        padd(Zd, monom(m, mask))
    NegB = norm(pmulpoly(tZ, Zd))
    return PosA_cross, PosA_same, PosB, NegA, NegB


def main(nmax=5, trials=300, seed=1349):
    rnd = random.Random(seed)
    st = Counter()
    cfg = 0
    s1neg_ex = []
    s2neg_ex = []
    for n in range(5, nmax + 1):
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            allp = list(itertools.combinations(range(n), 2))
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for mm in range(1, min(8, len(free)) + 1):
                for eset in itertools.combinations(free, mm):
                    if rnd.random() > 0.5:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        if cfg >= trials:
                            break
                        try:
                            (PC, PS, PB, NA, NB) = build_parts(
                                n, list(eset), g, a, b, y1, y2)
                        except Exception:           # noqa: BLE001
                            continue
                        cfg += 1
                        keys = set(PC) | set(PS) | set(PB) | set(NA) | set(NB)
                        has1n = has2n = hasJ = False
                        for e in keys:
                            s1 = PB.get(e, 0) - NA.get(e, 0)
                            s2 = (PC.get(e, 0) + PS.get(e, 0)
                                  - NB.get(e, 0))
                            c11 = s1 + s2
                            if s1 < 0:
                                has1n = True
                            if s2 < 0:
                                has2n = True
                            if c11 < 0:
                                hasJ = True
                        st["cfg"] += 1
                        st["s1neg"] += has1n
                        st["s2neg"] += has2n
                        st["c11neg"] += hasJ
                        if has1n and len(s1neg_ex) < 3:
                            s1neg_ex.append((n, list(eset),
                                             (g, a, b, y1, y2)))
                        if has2n and len(s2neg_ex) < 3:
                            s2neg_ex.append((n, list(eset),
                                             (g, a, b, y1, y2)))
                    if cfg >= trials:
                        break
                if cfg >= trials:
                    break
            if cfg >= trials:
                break
        print(f"[budget2] n={n}: {dict(st)}", flush=True)
        if cfg >= trials:
            break
    print("== budget2 summary ==", dict(st), flush=True)
    print("s1neg examples:", s1neg_ex, flush=True)
    print("s2neg examples:", s2neg_ex, flush=True)
    return st


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tr = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    main(nmax, tr)
