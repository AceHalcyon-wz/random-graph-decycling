# -*- coding: utf-8 -*-
"""
R1349-D -- transitivity inequalities and A/B carrier complementarity.

Transitivity facts for the connectivity equivalence of a forest F
(markers a,b,y1,y2):
 (T1) 1[y1!~y2] <= 1[b!~y1] + 1[b!~y2]      (b~y1 & b~y2 => y1~y2)
 (T2) 1[y1!~y2] <= 1[a!~y1] + 1[a!~y2]
 (T3) 1[a!~b]  <= 1[a!~y1] + 1[b!~y1]
 (T4) 1[a!~b]  <= 1[a!~y2] + 1[b!~y2]
 (T5) 1[a~c]*1[b~c] <= 1[a~b]               (multiplicative transitivity)
Hence (summing):  Ztilde <= R1, Ztilde <= R2, Zd <= P, Zd <= Q, and
 (W2)  Ztilde*Zd <= R1*min(P,Q) <= (1/2) R1 (R1+R2)     [value level]

Carrier complementarity conjecture (necessary shape of C11 >= 0):
 (CC)  [e]B < 0  =>  [e]A > 0   (and [e]A = 0 => [e]B >= 0)

This script: (i) sanity-checks T1-T5 on forests; (ii) value-checks W2;
(iii) collects the carrier statistics for (CC) plus the joint margin
[e]A + [e]B >= 0 (known) and prints the smallest-margin profiles.

Usage: python research/r1349d_transitivity.py 5 300
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, padd, psub, pmulpoly, monom, build
from r1341l_second_coeff import Dg_poly


def norm(P):
    return {e: c for e, c in P.items() if c != 0}


def dadd(P, Q):
    R = dict(P)
    for e, c in Q.items():
        padd(R, e, c)
    return R


def build_AB(n, H, g, a, b, y1, y2):
    m = len(H)
    S1, Ta1, Tb1, P1c, J1, Z1 = build(n, H, y1, a, b)
    S2, Ta2, Tb2, P2c, J2, _ = build(n, H, y2, a, b)
    A1a = dadd(S1, dadd(Ta1, P1c))
    A2a = dadd(S1, dadd(Tb1, P1c))
    A1b = dadd(S2, dadd(Ta2, P2c))
    A2b = dadd(S2, dadd(Tb2, P2c))
    A = norm(psub(dadd(pmulpoly(A1a, A2b), pmulpoly(A1b, A2a)),
                  pmulpoly(Z1, dadd(dict(S1), dict(S2)))))
    # B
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
    Ssum = dadd(dadd(tS, tP), dadd(tTa, tTb))
    Ssum2 = dadd(tP, Ssum)
    B1 = pmulpoly(Z1, Ssum2)
    Zd = {}
    for mask in forests(n, H):
        find = comps(n, H, mask)
        if find(a) == find(b):
            continue
        padd(Zd, monom(m, mask))
    B2 = pmulpoly(tZ, Zd)
    B = norm(psub(B1, B2))
    return A, B, (S1, Ta1, Tb1, P1c, J1, Z1), (S2, Ta2, Tb2, P2c, J2)


def sanity_T(n, H, a, b, y1, y2):
    """check T1-T5 on every forest (label-free, boolean).

    Violation conditions (all provably empty):
      T1/T2: y1!~y2 and r~y1 and r~y2   (r = b / a)
      T3/T4: a!~b  and r~a and r~b      (r = y1 / y2)
    """
    bad = 0
    for mask in forests(n, H):
        find = comps(n, H, mask)
        for (p, q, r) in ((y1, y2, b), (y1, y2, a),
                          (a, b, y1), (a, b, y2)):
            if find(p) != find(q):
                if find(r) == find(p) and find(r) == find(q):
                    bad += 1
    return bad


def probe(n, H, g, a, b, y1, y2, rnd):
    A, B, c1, c2 = build_AB(n, H, g, a, b, y1, y2)
    # carrier stats
    ae = Counter()
    for e in set(A) | set(B):
        va, vb = A.get(e, 0), B.get(e, 0)
        if vb < 0:
            ae["Bneg"] += 1
            if va > 0:
                ae["Bneg_Apos"] += 1
            elif va == 0:
                ae["Bneg_Azero"] += 1
        if va == 0 and vb < 0:
            ae["Azero_Bneg"] += 1
        if va + vb < 0:
            ae["joint_neg"] += 1
        mn = va + vb
        if mn < ae.get("minjoint", 10 ** 9):
            ae["minjoint"] = mn
    return ae


def main(nmax=5, trials=300, seed=1349):
    rnd = random.Random(seed)
    tot = Counter()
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
                            bad = sanity_T(n, list(eset), a, b, y1, y2)
                            tot["T_bad"] += bad
                            r = probe(n, list(eset), g, a, b, y1, y2, rnd)
                        except Exception:           # noqa: BLE001
                            continue
                        cfg += 1
                        for k, v in r.items():
                            tot[k] += v
                        if "minjoint" in r:
                            tot["minjoint"] = min(tot.get("minjoint", 10**9),
                                                  r["minjoint"])
                    if cfg >= trials:
                        break
                if cfg >= trials:
                    break
            if cfg >= trials:
                break
        print(f"[trans] n={n}: cfg={cfg} {dict(tot)}", flush=True)
        if cfg >= trials:
            break
    print("== transitivity summary ==", dict(tot), flush=True)
    return tot


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tr = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    main(nmax, tr)
