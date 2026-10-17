# -*- coding: utf-8 -*-
"""
R1348-C -- which layer carries the positivity of A?

A = Delta1*Delta2 + D1 + D2   (R1345(a))
  D_i = A1^(yi) A2^(yi) - Z_H S^(yi)  (the two "sub-D" polynomials)
Reports coefficientwise negative counts for each of:
  P1 = Delta1*Delta2,  P2 = D1+D2,  A = P1+P2,  B,  C11 = A+B.
on n=5 full enumeration and n=6 sampling.

Usage: python research/r1348c_layer_anatomy.py 5
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, padd, psub, pmulpoly, monom, build
from r1341l_second_coeff import Dg_poly


def dadd(P, Q):
    R = dict(P)
    for e, c in Q.items():
        padd(R, e, c)
    return R


def normalize(P):
    return {e: c for e, c in P.items() if c != 0}


def nneg(P):
    return sum(1 for c in P.values() if c < 0)


def anatomy(n, H, g, a, b, y1, y2):
    m = len(H)
    S1, Ta1, Tb1, P1d, J1, Z1 = build(n, H, y1, a, b)
    S2, Ta2, Tb2, P2d, J2, Z2 = build(n, H, y2, a, b)
    A1a = dadd(S1, dadd(Ta1, P1d))
    A2a = dadd(S1, dadd(Tb1, P1d))
    A1b = dadd(S2, dadd(Ta2, P2d))
    A2b = dadd(S2, dadd(Tb2, P2d))
    # Delta_1 = A1a - A1b ; Delta_2 = A2b - A2a
    D1p = normalize(psub(dict(A1a), dict(A1b)))
    D2p = normalize(psub(dict(A2b), dict(A2a)))
    P1 = normalize(pmulpoly(D1p, D2p))
    # D_1 = A1a*A2a - Z1*S1 ; D_2 = A1b*A2b - Z1*S2
    DD1 = normalize(psub(pmulpoly(A1a, A2a), pmulpoly(Z1, S1)))
    DD2 = normalize(psub(pmulpoly(A1b, A2b), pmulpoly(Z1, S2)))
    P2 = normalize(dadd(DD1, DD2))
    A = normalize(dadd(P1, P2))
    return P1, P2, A, DD1, DD2


def mode_exh(nmax=5, seed=59, n6trials=0):
    rnd = random.Random(seed)
    agg = Counter()
    for n in range(5, nmax + 1):
        trials = 0
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            if len(rest) < 4:
                continue
            allp = list(itertools.combinations(range(n), 2))
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for mm in range(1, min(8, len(free)) + 1):
                for eset in itertools.combinations(free, mm):
                    if mm >= 6 and rnd.random() > 0.4:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        if n == 6 and n6trials and trials >= n6trials:
                            continue
                        trials += 1
                        try:
                            P1, P2, A, DD1, DD2 = anatomy(
                                n, list(eset), g, a, b, y1, y2)
                        except Exception:           # noqa: BLE001
                            agg["exc"] += 1
                            continue
                        agg["cfg"] += 1
                        for tag, X in (("P1", P1), ("P2", P2), ("A", A),
                                       ("DD1", DD1), ("DD2", DD2)):
                            if nneg(X):
                                agg[tag + "_neg"] += 1
                        if nneg(P1) == 0:
                            agg["P1_allpos"] += 1
                        if nneg(P2) == 0:
                            agg["P2_allpos"] += 1
                        if nneg(A) == 0:
                            agg["A_allpos"] += 1
        print(f"[layer] n={n} done: {dict(agg)}", flush=True)
    print("== layer summary ==", dict(agg), flush=True)
    try:
        import json
        from decycling.paths import out
        path = out("finiten", f"r1348c_layer_n{nmax}.json")
        with open(path, "w", encoding="utf-8") as fh:
            json.dump({f"{k}": v for k, v in agg.items()}, fh,
                      ensure_ascii=False, indent=1)
        print("dumped:", path, flush=True)
    except Exception as exc:                        # noqa: BLE001
        print("dump failed:", exc, flush=True)
    return agg


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    t6 = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    mode_exh(nmax, n6trials=t6)
