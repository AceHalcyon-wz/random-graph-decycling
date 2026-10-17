# -*- coding: utf-8 -*-
"""R1298: C2 cross-term structure for T={u,v,a,b} (rays, symbolically in x0).

Findings (all exact, 18 practice instances: 12 here + 6 earlier):
  C2(full T={u,v,a,b}) = X(N)*[(x_u+x_v)^2 + (x_a+x_b)^2] + cross,
  cross = -(c_ua*x_u*x_a + c_av*x_a*x_v + c_bu*x_b*x_u + c_bv*x_b*x_v),
  with ALL c_ij >= 0  (18/18 zero violations).
  => C2 <= 0 follows from (a) X(N) <= 0 [main case] and (b) all c_ij >= 0
     [new clean sub-target R1298-A].

Also re-confirms R1297-C: C2({u,v}) = (x_u+x_v)^2 X(N), C2({a,b}) = (x_a+x_b)^2 X(N).

Landed: finiten/r1298_c2_cross.json
"""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402

import sympy as sp  # noqa: E402


def rays(nv, edges, e_idx, ta, tb, T, prefix):
    m = len(edges)
    Tl = list(T)
    K = len(Tl)
    xs = sp.symbols(prefix + '0:%d' % K, positive=True)
    X0 = dict(zip(range(K), xs))
    P1 = [sp.Integer(0)] * (K + 1); A = [sp.Integer(0)] * (K + 1); B = [sp.Integer(0)] * (K + 1)
    C = [sp.Integer(0)] * (K + 1); P0 = [sp.Integer(0)] * (K + 1); D = [sp.Integer(0)] * (K + 1)
    for mask in range(1 << m):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        ok = True
        w = sp.Integer(1)
        for i in range(m):
            if mask >> i & 1:
                pu, pv, ww = edges[i]
                ru, rv = find(pu), find(pv)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                w *= sp.Integer(ww)
        if not ok:
            continue
        blocks = {}
        for i, t in enumerate(Tl):
            blocks.setdefault(find(t), []).append(i)
        Aset = set(i for i, t in enumerate(Tl) if find(ta) == find(t))
        Bset = set(i for i, t in enumerate(Tl) if find(t) == find(tb))
        p = (find(ta) == find(tb))
        eps = (mask >> e_idx) & 1
        phi = [sp.Integer(0)] * (K + 1)
        phic = [sp.Integer(0)] * (K + 1)
        for S in range(1 << K):
            Sidx = [i for i in range(K) if S >> i & 1]
            if not all(sum(1 for i in blk if i in Sidx) <= 1 for blk in blocks.values()):
                continue
            wS = sp.Integer(1)
            for i in Sidx:
                wS *= X0[i]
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
    Cm = []
    for mm in range(2 * K + 1):
        tot = sp.Integer(0)
        for i in range(K + 1):
            j = mm - i
            if 0 <= j <= K:
                tot += P1[i] * (B[j] + C[j]) - P0[i] * (A[j] + D[j])
        Cm.append(sp.expand(tot))
    return Cm, xs


U, A_, V, B_ = sp.symbols('U A V B', positive=True)


def cross_coefs(nv, edges):
    Cf, xf = rays(nv, edges, 0, 1, 3, (0, 1, 2, 3), "f")
    Cuv, xp = rays(nv, edges, 0, 1, 3, (0, 2), "p")
    Cab, xq = rays(nv, edges, 0, 1, 3, (1, 3), "q")
    XN = Cf[0]
    cf2 = Cf[2].subs({xf[0]: U, xf[1]: A_, xf[2]: V, xf[3]: B_})
    cuv2 = Cuv[2].subs({xp[0]: U, xp[1]: V})
    cab2 = Cab[2].subs({xq[0]: A_, xq[1]: B_})
    ok_uv = (sp.simplify(cuv2 - (U + V) ** 2 * XN) == 0)
    ok_ab = (sp.simplify(cab2 - (A_ + B_) ** 2 * XN) == 0)
    cross = sp.expand(cf2 - cuv2 - cab2)
    P = sp.Poly(cross, U, A_, V, B_)
    c = [P.coeff_monomial(U * A_), P.coeff_monomial(A_ * V),
         P.coeff_monomial(B_ * U), P.coeff_monomial(B_ * V)]
    others = sp.expand(cross - sum(ci * mi for ci, mi in zip(c, [U * A_, A_ * V, B_ * U, B_ * V])))
    return XN, ok_uv, ok_ab, c, others


def main():
    rng = random.Random(12982)
    EN = [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4), (0, 5), (1, 5), (2, 5), (3, 5)]
    viol = 0
    tot = 0
    rows = []
    cases = []
    for rep in range(6):
        w = [rng.choice([1, 2, 3, 7, 1000]) for _ in EN]
        cases.append(("K42_%d" % rep, [(u, v, ww) for (u, v), ww in zip(EN, w)], 6))
    for rep in range(6):
        nv = 6
        edges = [(0, 2, rng.choice([1, 2, 3]))]
        es = {(0, 2)}
        while len(edges) < rng.randint(8, 10):
            u = rng.randrange(nv); v = rng.randrange(nv)
            if u == v:
                continue
            key = (min(u, v), max(u, v))
            if key in es:
                continue
            es.add(key)
            edges.append((u, v, rng.choice([1, 2, 3, 5])))
        cases.append(("rnd6_%d" % rep, edges, nv))
    for name, E, nv in cases:
        XN, ok1, ok2, c, others = cross_coefs(nv, E)
        tot += 1
        good = (ok1 and ok2 and others == 0 and all(ci <= 0 for ci in c))
        if not good:
            viol += 1
        rows.append({"case": name, "XN": str(XN), "uv": bool(ok1), "ab": bool(ok2),
                     "cross_coefs": [str(ci) for ci in c], "others_zero": bool(others == 0),
                     "all_nonpos": all(ci <= 0 for ci in c)})
        print("OK " if good else "VIOL", name, "XN=", XN, "coefs=", [str(ci) for ci in c][:2], flush=True)
    print("R1298 cross-coef scan: %d cases; violations: %d" % (tot, viol), flush=True)
    fn = out("finiten", "r1298_c2_cross.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump({"total": tot, "violations": viol, "rows": rows}, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
