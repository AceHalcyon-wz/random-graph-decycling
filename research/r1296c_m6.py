# -*- coding: utf-8 -*-
"""R1296c: single step m=6 of the all-ones chain (K_{4,6}+e0, unit weights).

2^29 subsets; est. ~35-40 min.  Check: 36 terms -> 14, no odd powers,
all coefficients nonneg, c_6 = ?.  Landed: finiten/r1296c_m6.json
"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402

import sympy as sp  # noqa: E402


def X_sym(nv, edges, e_idx, ta, tb):
    m = len(edges)
    A1 = B0 = A0 = B1 = sp.Integer(0)
    for mask in range(1 << m):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        ok = True
        for i in range(m):
            if mask >> i & 1:
                pu, pv, _w = edges[i]
                ru, rv = find(pu), find(pv)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
        if not ok:
            continue
        w = sp.Integer(1)
        for i in range(m):
            if mask >> i & 1:
                w *= edges[i][2]
        eps = (mask >> e_idx) & 1
        conn = (find(ta) == find(tb))
        if eps:
            if conn:
                B1 += w
            else:
                A1 += w
        else:
            if conn:
                B0 += w
            else:
                A0 += w
    return sp.expand(A1 * B0 - A0 * B1)


def main():
    t0 = time.time()
    m = 6
    E = [(0, 2, sp.Integer(1))]
    for h in range(4, 4 + m):
        for i in range(4):
            E.append((i, h, sp.Integer(1)))
    print("building X0 (%d edges)..." % len(E), flush=True)
    X0 = X_sym(4 + m, E, 0, 1, 3)
    print("X0 =", X0, "(%.1fs)" % (time.time() - t0), flush=True)
    a0, a1, a2, a3 = sp.symbols('a0:4', positive=True)
    z = 4 + m
    Em = E + [(z, 0, a0), (z, 1, a1), (z, 2, a2), (z, 3, a3)]
    print("building Xm (%d edges, 2^%d subsets) ..." % (len(Em), len(Em)), flush=True)
    Xm = X_sym(5 + m, Em, 0, 1, 3)
    print("Xm done (%.1fs), terms=%d" % (time.time() - t0, len(sp.Poly(Xm, a0, a1, a2, a3).terms())), flush=True)
    fac = (1 + a0 + a2) ** 2 * (1 + a1 + a3) ** 2
    rho = sp.cancel(Xm / (fac * X0))
    num, den = sp.fraction(rho)
    num = sp.expand(num)
    den = sp.expand(den)
    s0, e0v, s1, e1v = sp.symbols('s0 e0 s1 e1')
    u, v = sp.symbols('u v')
    Nsub = sp.expand(num.subs({a2: s0 - a0, a3: s1 - a1}))
    Nuv = sp.expand(Nsub.subs({a0: (s0 + u) / 2, a1: (s1 + v) / 2}))
    P = sp.Poly(sp.expand(Nuv), u, v)
    odd = sum(1 for mm, cc in P.terms() if mm[0] % 2 == 1 or mm[1] % 2 == 1)
    Nu = sp.expand(Nuv.subs({u ** 2: e0v, v ** 2: e1v}))
    NuP = sp.Poly(Nu, s0, s1, e0v, e1v)
    neg = [(mono, c) for mono, c in NuP.terms() if c < 0]
    cs1 = sp.expand(Nu.subs({s0: 0, e0v: 0, e1v: 0}))
    data = {"m": m, "X0": str(X0), "num_terms": len(sp.Poly(num, a0, a1, a2, a3).terms()),
            "compressed_terms": len(NuP.terms()), "odd": odd,
            "all_coeffs_nonneg": len(neg) == 0,
            "s1_only_part": str(cs1), "c": str(cs1.subs(s1, 0)),
            "compressed": str(Nu), "neg_terms": [(list(mn), str(c)) for mn, c in neg[:10]],
            "time_s": round(time.time() - t0, 1)}
    print("m=6:", "all-nonneg=%s odd=%d c=%s (%.1fs)" % (
        data["all_coeffs_nonneg"], odd, data["c"], time.time() - t0), flush=True)
    print("compressed:", str(Nu)[:700], flush=True)
    fn = out("finiten", "r1296c_m6.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
