# -*- coding: utf-8 -*-
"""R2304: exact cancellation in Z_theta + structure of the induction remainder.

Two independent symbolic facts.

(F1) Z_theta's four-term forest GF collapses, because the |S|=2 terms cancel:
  Z = prod_i (U_i-T_i) + sum_i T_i prod_{j!=i}(U_j-T_j)
    = U1U2U3 - (U1 T2 T3 + U2 T1 T3 + U3 T1 T2) + 2 T1T2T3,
with U_i=(1+t)^{l_i}, T_i=t^{l_i}.  Verified symbolically and against brute
forest enumeration.

(F2) The R2303-A(ii) induction remainder
  R(a,b,c) = S(a,b,c+1) - t(1+t) S(a,b,c)
is examined: its lowest t-degree, factorization and coefficient pattern across
a grid of (a,b,c).  A uniform formula for R would prove S_theta >=coeff 0 for
ALL path lengths by induction on c; otherwise we record the exact obstruction.

HONESTY NOTE: an earlier Euler-operator derivation of (Z')^2-Z''Z =
(A^2-BZ)/(u^2v^2) is WRONG (D acting on the explicit 1/u,1/v coefficients
produces extra terms); r2303_theta_euler.py fails with a residual 1/(t+1)
denominator.  It is recorded as a no-go and is NOT used here.

Output: research/cert/r2304_theta_symbolic.json
"""
import json
import os
from itertools import combinations

import sympy as sp

from r2290_wagner_newton import forest_masks, rayleigh
from r2302_theta_closed import theta_closed
from r2302_theta_turan import build_theta

HERE = os.path.dirname(os.path.abspath(__file__))
t = sp.symbols("t", positive=True)


def Z_simple(lens):
    U = [(1 + t) ** L for L in lens]
    T = [t ** L for L in lens]
    return sp.expand(U[0] * U[1] * U[2]
                     - U[0] * T[1] * T[2] - U[1] * T[0] * T[2]
                     - U[2] * T[0] * T[1] + 2 * T[0] * T[1] * T[2])


def brute_Z(lens):
    E, nv = build_theta(lens)
    masks = forest_masks(E, nv)
    return sp.expand(sum(t ** bin(a).count("1") for a in masks))


def remainder(a, b, c):
    _, S0 = theta_closed((a, b, c))
    _, S1 = theta_closed((a, b, c + 1))
    R = sp.expand(S1 - t * (1 + t) * S0)
    poly = sp.Poly(R, t)
    cs = poly.all_coeffs()
    lowest = 0
    while cs[-1 - lowest] == 0 and lowest < len(cs) - 1:
        lowest += 1
    return {"lens": [a, b, c],
            "R_all_coeffs_nonnegative": all(x >= 0 for x in cs),
            "R_min_coeff": str(min(cs)),
            "R_terms": len(poly.terms()),
            "R_lowest_degree": lowest,
            "R_factor": str(sp.factor(R))[:220]}


def main():
    f1 = []
    for lens in [(1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2), (1, 2, 3),
                 (2, 3, 4), (3, 3, 3), (2, 4, 4), (3, 4, 5)]:
        Zs = Z_simple(lens)
        Zref, _ = theta_closed(lens)
        Zb = brute_Z(lens)
        f1.append({"lens": list(lens),
                   "simple_vs_4term_residual": str(sp.simplify(Zs - Zref)),
                   "simple_vs_brute_residual": str(sp.simplify(Zs - Zb)),
                   "exact": sp.simplify(Zs - Zref) == 0
                   and sp.simplify(Zs - Zb) == 0})
        print("F1", lens, f1[-1]["exact"], flush=True)
    f2 = []
    for a in (1, 2, 3):
        for b in (a, a + 1, a + 2):
            for c in range(max(b, 1), 6):
                if a + b + c + 1 > 14:
                    continue
                r = remainder(a, b, c)
                f2.append(r)
    out = {
        "F1_all_exact": all(r["exact"] for r in f1),
        "F1_cases": len(f1),
        "F1_detail": f1,
        "F2_cases": len(f2),
        "F2_all_remainders_nonnegative":
            all(r["R_all_coeffs_nonnegative"] for r in f2),
        "F2_lowest_degree_pattern":
            sorted(set((r["lens"][0], r["lens"][1], r["R_lowest_degree"])
                       for r in f2))[:20],
        "F2_sample": f2[:8],
        "euler_no_go": "r2303_theta_euler.py: (Z')^2-Z''Z=(A^2-BZ)/(u^2v^2) "
                       "is false because D=DU/u+DT/v has t-dependent coefficients; "
                       "sympy leaves a 1/(t+1) denominator. Not used.",
    }
    p = os.path.join(HERE, "r2304_theta_symbolic.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in out.items()
                      if k in ("F1_all_exact", "F1_cases", "F2_cases",
                               "F2_all_remainders_nonnegative")},
                     ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
