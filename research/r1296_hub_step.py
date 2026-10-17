# -*- coding: utf-8 -*-
"""R1296: the all-ones chain -- rigorous positivity of rho_m for K_{4,m}+e0.

Chain step m:  X(N_m + merged hub(a0..a3)) = rho_m * (1+a0+a2)^2(1+a1+a3)^2 * X(N_m),
where N_m = K_{4,m}+e0 with ALL vertices/edges of unit weight, X(N_m) = -C_m < 0.

rigorous claim to test: the numerator of rho_m, as a polynomial in (a0..a3),
admits a NONNEGATIVE grouping:
  - it is even under (0<->2), (1<->3)  =>  polynomial in s0=a0+a2, e0=(a0-a2)^2,
    s1=a1+a3, e1=(a1-a3)^2;
  - all coefficients are >= 0 and the term c_m (s1+1)^2 with c_m > 0 is present
    => numerator >= c_m > 0  (so rho_m > 0, sign preserved).

m=2: numerator = 325/4 e0 e1 + 75/4 e0 s1^2 + 100 e0 s1 + 75/4 e1 s0^2 + 100 e1 s0
     + 25/4 s0^2 s1^2 + 35 s0^2 s1 + 18 s0^2 + 35 s0 s1^2 + 171 s0 s1 + 36 s0
     + 18 s1^2 + 36 s1 + 18;  c_2 = 18.
m=3: same support, c_3 = 22.
Landed: finiten/r1296_hub_step.json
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


def step(m):
    t0 = time.time()
    E = [(0, 2, sp.Integer(1))]
    for h in range(4, 4 + m):
        for i in range(4):
            E.append((i, h, sp.Integer(1)))
    X0 = X_sym(4 + m, E, 0, 1, 3)
    a0, a1, a2, a3 = sp.symbols('a0:4', positive=True)
    z = 4 + m
    Em = E + [(z, 0, a0), (z, 1, a1), (z, 2, a2), (z, 3, a3)]
    Xm = X_sym(5 + m, Em, 0, 1, 3)
    fac = (1 + a0 + a2) ** 2 * (1 + a1 + a3) ** 2
    rho = sp.cancel(Xm / (fac * X0))
    num, den = sp.fraction(rho)
    num = sp.expand(num)
    den = sp.expand(den)
    nterms = len(sp.Poly(num, a0, a1, a2, a3).terms())
    # symmetry compression
    s0, e0v, s1, e1v = sp.symbols('s0 e0 s1 e1')
    u, v = sp.symbols('u v')
    Nsub = sp.expand(num.subs({a2: s0 - a0, a3: s1 - a1}))
    Nuv = sp.expand(Nsub.subs({a0: (s0 + u) / 2, a1: (s1 + v) / 2}))
    P = sp.Poly(sp.expand(Nuv), u, v)
    odd = sum(1 for mm, cc in P.terms() if mm[0] % 2 == 1 or mm[1] % 2 == 1)
    Nu = sp.expand(Nuv.subs({u ** 2: e0v, v ** 2: e1v}))
    NuP = sp.Poly(Nu, s0, s1, e0v, e1v)
    terms = NuP.terms()
    ncomp = len(terms)
    neg = [(mono, c) for mono, c in terms if c < 0]
    coef_ok = len(neg) == 0
    # find the (s1+1)^2 part: constant in s0 and e0,e1: coefficient of s1^2 = s1 = const when others 0
    cs1 = Nu.subs({s0: 0, e0v: 0, e1v: 0})
    cs1 = sp.expand(cs1)
    c_const = cs1.subs(s1, 0)
    print("m=%d: X0=%s ; rho num terms=%d ; compressed=%d ; odd=%d ; all-coeffs-nonneg=%s" % (
        m, X0, nterms, ncomp, odd, coef_ok), flush=True)
    print("   (s1-only part) = %s  -> if = c(s1+1)^2, c = %s" % (cs1, c_const), flush=True)
    print("   compressed = %s" % str(Nu)[:700], flush=True)
    print("   [%.1fs]" % (time.time() - t0), flush=True)
    return {"m": m, "X0": str(X0), "num_terms": nterms, "compressed_terms": ncomp,
            "odd_power_terms": odd, "all_coeffs_nonneg": coef_ok,
            "s1_only_part": str(cs1), "c": str(c_const),
            "compressed": str(Nu), "time_s": round(time.time() - t0, 1)}


def main():
    rows = []
    for m in (2, 3, 4):
        rows.append(step(m))
    fn = out("finiten", "r1296_hub_step.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump({"rows": rows}, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
