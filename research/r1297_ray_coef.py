# -*- coding: utf-8 -*-
"""R1297: ray-coefficient positivity scan.

For a ray x = t * x0 (t > 0) of star weights, X(N + z-star_T(t x0)) is a
polynomial in t of degree <= 2|T|:
    X(N')  =  sum_m C_m t^m,      C_0 = X(N).
Claim (R1297-A, to test):  C_m <= 0 for all m >= 1  whenever X(N) < 0.
If true: X(N') <= C_0 < 0 for all t > 0 directly (termwise), and the star-sign
law follows on every ray (hence everywhere).

C_m = sum_{i+j=m} [ P1_i (B_j + C_j) - P0_i (A_j + D_j) ], where
  A_i = eps1p0 & |S|=i & Phi,  P1_i = eps1p0 & |S|=i & phiC,
  B_i = eps0p1 & Phi, C_i = eps0p0 & Phi, P0_i = eps0p0 & phiC, D_i = eps1p1 & Phi.
Landed: finiten/r1297_ray_coef.json
"""
import json
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402


def ray_coefs(nv, edges, e_idx, ta, tb, T, x0):
    m = len(edges)
    Tl = list(T)
    K = len(Tl)
    P1 = [Fr(0)] * (K + 1); A = [Fr(0)] * (K + 1); B = [Fr(0)] * (K + 1)
    C = [Fr(0)] * (K + 1); P0 = [Fr(0)] * (K + 1); D = [Fr(0)] * (K + 1)
    for mask in range(1 << m):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        ok = True
        w = Fr(1)
        for i in range(m):
            if mask >> i & 1:
                pu, pv, ww = edges[i]
                ru, rv = find(pu), find(pv)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                w *= Fr(ww)
        if not ok:
            continue
        blocks = {}
        for i, t in enumerate(Tl):
            blocks.setdefault(find(t), []).append(i)
        Aset = set(i for i, t in enumerate(Tl) if find(ta) == find(t))
        Bset = set(i for i, t in enumerate(Tl) if find(t) == find(tb))
        p = (find(ta) == find(tb))
        eps = (mask >> e_idx) & 1
        phi = [Fr(0)] * (K + 1)
        phic = [Fr(0)] * (K + 1)
        for S in range(1 << K):
            Sidx = [i for i in range(K) if S >> i & 1]
            if not all(sum(1 for i in blk if i in Sidx) <= 1 for blk in blocks.values()):
                continue
            wS = Fr(1)
            for i in Sidx:
                wS *= Fr(x0[Tl[i]])
            k = len(Sidx)
            phi[k] += wS
            conn = p or any((u in Aset and v in Bset and u != v) for u in Sidx for v in Sidx)
            if not conn:
                phic[k] += wS
        for k in range(K + 1):
            if eps == 1 and p == 0:
                A[k] += w * phi[k]; P1[k] += w * phic[k]
            elif eps == 0 and p == 1:
                B[k] += w * phi[k]
            elif eps == 0 and p == 0:
                C[k] += w * phi[k]; P0[k] += w * phic[k]
            elif eps == 1 and p == 1:
                D[k] += w * phi[k]
    coef = [Fr(0)] * (2 * K + 1)
    for i in range(K + 1):
        for j in range(K + 1):
            coef[i + j] += P1[i] * (B[j] + C[j]) - P0[i] * (A[j] + D[j])
    return coef


def main():
    rng = random.Random(12972)
    rows = []
    bad = 0
    tot = 0
    cases = []
    # K_{4,2}+e0 with several weight sets
    EN0 = [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4), (0, 5), (1, 5), (2, 5), (3, 5)]
    for rep in range(4):
        w = [rng.choice([1, 2, 3, 7, 1000]) for _ in EN0]
        cases.append(("K42_%d" % rep, 6, [(u, v, ww) for (u, v), ww in zip(EN0, w)], 0, 1, 3))
    # random n=6 graphs
    for rep in range(8):
        nv = 6
        edges = [(0, 2, rng.choice([1, 2, 3]))]
        es = {(0, 2)}
        while len(edges) < 9:
            u = rng.randrange(nv); v = rng.randrange(nv)
            if u == v:
                continue
            key = (min(u, v), max(u, v))
            if key in es:
                continue
            es.add(key)
            edges.append((u, v, rng.choice([1, 2, 3, 5])))
        cases.append(("rnd6_%d" % rep, nv, edges, 0, 1, 3))

    Tsets = [(0, 1, 2, 3), (0, 2), (1, 3), (0, 1), (0, 1, 2), (1, 2, 3), (0, 1, 3, 5)]
    for name, nv, edges, ei, ta, tb in cases:
        for T in Tsets:
            if max(T) >= nv:
                continue
            x0 = {t: rng.choice([1, 2, 3, 5]) for t in T}
            coef = ray_coefs(nv, edges, ei, ta, tb, T, x0)
            tot += 1
            pos = [i for i, c in enumerate(coef) if c > 0]
            if coef[0] < 0 and pos:
                bad += 1
                rows.append({"case": name, "T": list(T), "x0": x0, "C0": str(coef[0]),
                             "pos_coefs": [(i, str(coef[i])) for i in pos[:4]]})
                print("POS COEF:", name, T, "->", [(i, str(coef[i])) for i in pos[:4]], flush=True)
    print("ray-coef scan: %d cases; positive-coefficient violations: %d" % (tot, bad), flush=True)
    fn = out("finiten", "r1297_ray_coef.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump({"total": tot, "violations": bad, "rows": rows}, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
