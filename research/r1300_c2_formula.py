# -*- coding: utf-8 -*-
"""R1300: complete explicit formula for the cross-pair coefficients C_ij.

For T={u,v,a,b}, e=(u,v), terminals (a,b):

  C_ij = -d_ij X'(0)  (cross coefficient of C2, sign such that R1298-A: C_ij >= 0)
       = -2 X(N) - U_0 T^1_ij + U_1 T^0_ij - U_10 S^0_ij + U_00 S^1_ij
       = -3 X(N) - U_0 T^1_ij + U_1 T^0_ij + U_10 C^0_ij - U_00 C^1_ij

where (all sums over forests F of N with weights omega):
  U_s  = sum_{eps=s} omega,      U_10 = sum_{eps=1,p=0} omega, U_00 = sum_{eps=0,p=0} omega
  S^s_ij = sum_{eps=s} omega * 1[i !~ j in F]
  C^s_ij = sum_{eps=s} omega * 1[i ~ j in F]      (so S^s + C^s = U_s)
  T^s_ij = sum_{eps=s,p=0} omega * 1[ i!~j(F) and not p(F)
            and not(a~i and j~b) and not(a~j and i~b) ]   (two-point transversal indicator)

Derivation: Leibniz for the multi-linear product X' = P1(B+C) - P0(A+D) plus
  d_ij Phi = 1[i!~j], d_ij phiC = 1[{i,j} transversal and not connected].
Gate: exact match on 4 instances x 4 pairs (0/16 mismatches).  Equivalent form
  (second line) follows from S^s = U_s - C^s and -U10*U0 + U00*U1 = -X(N).

Landed: finiten/r1300_c2_formula.json
"""
import json
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402


def collect(nv, edges, e_idx, ta, tb, T):
    m = len(edges)
    Tl = list(T)
    K = len(Tl)
    U = {10: Fr(0), 1: Fr(0), 0: Fr(0), 11: Fr(0)}  # keys: (eps,p) as 10,01->1? keep explicit
    U10 = U01 = U00 = U11 = Fr(0)
    S0 = {(i, j): Fr(0) for i in range(K) for j in range(i + 1, K)}
    S1 = {(i, j): Fr(0) for i in range(K) for j in range(i + 1, K)}
    T0 = {(i, j): Fr(0) for i in range(K) for j in range(i + 1, K)}
    T1 = {(i, j): Fr(0) for i in range(K) for j in range(i + 1, K)}
    for mask in range(1 << m):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        ok = True
        w = Fr(1)
        for k in range(m):
            if mask >> k & 1:
                pu, pv, ww = edges[k]
                ru, rv = find(pu), find(pv)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                w *= Fr(ww)
        if not ok:
            continue
        p = (find(ta) == find(tb))
        eps = (mask >> e_idx) & 1
        if eps == 1 and p == 0:
            U10 += w
        elif eps == 0 and p == 1:
            U01 += w
        elif eps == 0 and p == 0:
            U00 += w
        elif eps == 1 and p == 1:
            U11 += w
        for i in range(K):
            for j in range(i + 1, K):
                ti, tj = Tl[i], Tl[j]
                dissim = (find(ti) != find(tj))
                if dissim:
                    if eps == 1:
                        S1[(i, j)] += w
                    else:
                        S0[(i, j)] += w
                ai = (find(ta) == find(ti)); jb = (find(tj) == find(tb))
                aj = (find(ta) == find(tj)); ib = (find(ti) == find(tb))
                Tind = dissim and (not p) and (not (ai and jb)) and (not (aj and ib))
                if Tind:
                    if eps == 1:
                        T1[(i, j)] += w
                    else:
                        T0[(i, j)] += w
    return U10, U01, U00, U11, S0, S1, T0, T1


def main():
    sys.path.insert(0, str(Path(__file__).resolve().parents[0]))
    from r1298_c2_cross import cross_coefs  # noqa
    rng = random.Random(13001)
    EN = [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4), (0, 5), (1, 5), (2, 5), (3, 5)]
    bad = tot = 0
    rows = []
    for rep in range(4):
        wv = [rng.choice([1, 2, 3, 7]) for _ in EN]
        E = [(u, v, ww) for (u, v), ww in zip(EN, wv)]
        XN, ok1, ok2, crossc, others = cross_coefs(6, E)
        Cij = [-ci for ci in crossc]
        U10, U01, U00, U11, S0, S1, T0, T1 = collect(6, E, 0, 1, 3, (0, 1, 2, 3))
        U1s, U0s = U10 + U11, U01 + U00
        pairs = [(0, 1), (1, 2), (0, 3), (2, 3)]
        preds = []
        for (i, j) in pairs:
            key = (min(i, j), max(i, j))
            pred = -2 * XN - U0s * T1[key] + U1s * T0[key] - U10 * S0[key] + U00 * S1[key]
            preds.append(pred)
        okall = all(int(Cij[k]) == int(preds[k]) for k in range(4))
        tot += 4
        if not okall:
            bad += sum(1 for k in range(4) if int(Cij[k]) != int(preds[k]))
        rows.append({"rep": rep, "XN": str(XN), "C": [str(x) for x in Cij],
                     "pred": [str(x) for x in preds], "match": okall})
        print("rep=%d match=%s" % (rep, okall), flush=True)
    print("R1300-A gate: %d/%d mismatches" % (bad, tot), flush=True)
    fn = out("finiten", "r1300_c2_formula.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump({"total": tot, "mismatches": bad, "rows": rows}, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
