# -*- coding: utf-8 -*-
"""
R1349-C -- cross-D decomposition of A.

Definitions on H (markers a,b; extra neighbours y1,y2 of g):
  X_i = Tb^(yi)+J^(yi)   ("b ~ yi"),   Y_i = Ta^(yi)+J^(yi)  ("a ~ yi"),
  J_i, P_i the all-connected / {a,b}|yi classes.
  A = X2 Y1 + X1 Y2 - Z(J1-P1) - Z(J2-P2)          (= Phi, R1345(e))

Test the CROSS-D quantities for coefficientwise non-negativity:
  E12 := X2 Y1 - Z (J1 - P1)
  E21 := X1 Y2 - Z (J2 - P2)
Note A = E12 + E21 EXACTLY.  If both are coefficientwise >= 0, Layer-1
is closed (E12/E21 are "mixed-side D-quantities").

Also report candidate  cand1 = (1/2) R1 R2 - Z(S1+S2)  coefficientwise
(R1344(f)'s candidate 1, here at coefficient level).

Usage: python research/r1349c_crossD.py 5 300
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import build, padd, psub, pmulpoly
from r1341l_second_coeff import Dg_poly


def norm(P):
    return {e: c for e, c in P.items() if c != 0}


def dadd(P, Q):
    R = dict(P)
    for e, c in Q.items():
        padd(R, e, c)
    return R


def dscale(P, s):
    return {e: s * c for e, c in P.items()}


def nneg(P):
    return sum(1 for c in P.values() if c < 0)


def probe(n, H, g, a, b, y1, y2):
    S1, Ta1, Tb1, Pc1, J1, Z1 = build(n, H, y1, a, b)
    S2, Ta2, Tb2, Pc2, J2, Z2 = build(n, H, y2, a, b)
    X1 = dadd(dict(Tb1), dict(J1))
    Y1 = dadd(dict(Ta1), dict(J1))
    X2 = dadd(dict(Tb2), dict(J2))
    Y2 = dadd(dict(Ta2), dict(J2))
    JP1 = norm(psub(dict(J1), dict(Pc1)))
    JP2 = norm(psub(dict(J2), dict(Pc2)))
    E12 = norm(psub(pmulpoly(X2, Y1), pmulpoly(Z1, JP1)))
    E21 = norm(psub(pmulpoly(X1, Y2), pmulpoly(Z1, JP2)))
    # A from engine, cross-check
    A = norm(dadd(dict(E12), dict(E21)))
    # candidate 1 (coefficient level)
    R1 = dadd(dict(S1), dadd(dict(Ta1), dict(Pc1)))
    R1 = dadd(R1, dadd(dict(S2), dadd(dict(Ta2), dict(Pc2))))
    R2 = dadd(dict(S1), dadd(dict(Tb1), dict(Pc1)))
    R2 = dadd(R2, dadd(dict(S2), dadd(dict(Tb2), dict(Pc2))))
    SS = dadd(dict(S1), dict(S2))
    cand1 = norm(psub(pmulpoly(R1, R2),
                      dscale(norm(pmulpoly(Z1, SS)), 2)))
    return (nneg(E12), nneg(E21), nneg(A), nneg(cand1),
            min(E12.values()) if E12 else 0,
            (n, H, g, a, b, y1, y2))


def main(nmax=5, trials=300, seed=1349):
    rnd = random.Random(seed)
    stat = {"cfg": 0, "E12_neg": 0, "E21_neg": 0, "A_neg": 0,
            "cand1_neg": 0}
    ex = []
    cfg = 0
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
                            r = probe(n, list(eset), g, a, b, y1, y2)
                        except Exception:           # noqa: BLE001
                            continue
                        cfg += 1
                        stat["cfg"] += 1
                        if r[0]:
                            stat["E12_neg"] += 1
                            if len(ex) < 5:
                                ex.append(("E12", r[5], r[0], r[4]))
                        if r[1]:
                            stat["E21_neg"] += 1
                        if r[2]:
                            stat["A_neg"] += 1
                        if r[3]:
                            stat["cand1_neg"] += 1
                    if cfg >= trials:
                        break
                if cfg >= trials:
                    break
            if cfg >= trials:
                break
        print(f"[crossD] n={n}: {stat}", flush=True)
        if cfg >= trials:
            break
    print("== crossD summary ==", stat, flush=True)
    for e in ex:
        print("neg example:", e, flush=True)
    return stat


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tr = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    main(nmax, tr)
