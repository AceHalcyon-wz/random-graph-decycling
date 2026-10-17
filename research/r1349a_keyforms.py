# -*- coding: utf-8 -*-
"""
R1349-A -- key-form probes.

(1) Is the (1,0)-key of D_g  ==  2 Z P^(y1) ?   (P = {a,b}|y1 class in H)
    (If so, K10/K01 are coefficientwise free -- product of indicator polys.)
(2) Is the (2,0)-key  ==  D_{y1}(H^{[y1]}) as POLYNOMIALS (K-3, coefficient
    level)?
(3) Coefficient-level test of the R1344(f) candidate:
        (1/2) R1 R2  -  Z_H (S1+S2)  >=  0      (coefficientwise)
    i.e.   R1 R2 - 2 Z_H (S1+S2)  >=  0   with integer coefficients.
    R1 = A1^(y1)+A1^(y2),  R2 = A2^(y1)+A2^(y2).

Usage: python research/r1349a_keyforms.py 5 400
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


def probe(n, H, g, a, b, y1, y2):
    S1, Ta1, Tb1, Pc1, J1, Z1 = build(n, H, y1, a, b)
    S2, Ta2, Tb2, Pc2, J2, Z2 = build(n, H, y2, a, b)
    A1a = dadd(S1, dadd(Ta1, Pc1))
    A2a = dadd(S1, dadd(Tb1, Pc1))
    A1b = dadd(S2, dadd(Ta2, Pc2))
    A2b = dadd(S2, dadd(Tb2, Pc2))
    Dg, mH = Dg_poly(n, H, g, a, b, [y1, y2])
    keys = {}
    for e, c in Dg.items():
        key = (e[mH], e[mH + 1])
        keys.setdefault(key, {})
        padd(keys[key], e[:mH], c)
    # (1) K10, K01 candidate: 2 Z P
    c10 = norm(dscale(norm(pmulpoly(Z1, Pc1)), 2))
    c01 = norm(dscale(norm(pmulpoly(Z2, Pc2)), 2))
    ok10 = norm(keys.get((1, 0), {})) == c10
    ok01 = norm(keys.get((0, 1), {})) == c01
    # (2) K20 via K-3 on H+(y1,y2)
    Hp = H + [(y1, y2)]
    K20c, _ = Dg_poly(n, Hp, y1, a, b, [])
    K02c, _ = Dg_poly(n, Hp, y2, a, b, [])
    ok20 = norm(keys.get((2, 0), {})) == norm(K20c)
    ok02 = norm(keys.get((0, 2), {})) == norm(K02c)
    # (3) R1R2 - 2 Z (S1+S2) coefficientwise >= 0 ?
    R1 = dadd(dict(A1a), dict(A1b))
    R2 = dadd(dict(A2a), dict(A2b))
    SS = dadd(dict(S1), dict(S2))
    cand = norm(psub(pmulpoly(R1, R2), dscale(norm(pmulpoly(Z1, SS)), 2)))
    negc = sum(1 for c in cand.values() if c < 0)
    mn = min(cand.values()) if cand else 0
    return ok10, ok01, ok20, ok02, negc, mn, (n, H, g, a, b, y1, y2)


def main(nmax=5, trials=400, seed=1349):
    rnd = random.Random(seed)
    stat = {"cfg": 0, "k10": 0, "k01": 0, "k20": 0, "k02": 0,
            "candneg": 0, "mincand": 10**9}
    firstbad = []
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
                        if stat["cfg"] >= trials:
                            break
                        try:
                            r = probe(n, list(eset), g, a, b, y1, y2)
                        except Exception:               # noqa: BLE001
                            continue
                        stat["cfg"] += 1
                        stat["k10"] += r[0]
                        stat["k01"] += r[1]
                        stat["k20"] += r[2]
                        stat["k02"] += r[3]
                        if r[4]:
                            stat["candneg"] += 1
                            if len(firstbad) < 5:
                                firstbad.append(r[6])
                        stat["mincand"] = min(stat["mincand"], r[5])
                    if stat["cfg"] >= trials:
                        break
                if stat["cfg"] >= trials:
                    break
            if stat["cfg"] >= trials:
                break
        print(f"[keyforms] n={n} done: {stat}", flush=True)
        if stat["cfg"] >= trials:
            break
    print("== summary ==", stat, flush=True)
    for fb in firstbad:
        print("cand-neg at:", fb, flush=True)
    return stat


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tr = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    main(nmax, tr)
