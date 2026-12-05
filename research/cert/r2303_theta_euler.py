# -*- coding: utf-8 -*-
"""R2303b: Euler-operator closed form for the theta average-Kahn witness.

Let u=1+t, v=t, U_i=u^{l_i}, T_i=v^{l_i}, and
  Z = U1U2U3 - U1T2T3 - U2T1T3 - U3T1T2 + 2 T1T2T3
(equivalent to R2302-A(i)'s Z_theta, with |S|=2 terms cancelling exactly).

With the weighted Euler operators
  D_U = sum_i l_i U_i d/dU_i,  D_T = sum_i l_i T_i d/dT_i,
  d/dt = D_U/u + D_T/v,  D_U + D_T = Lambda = l1+l2+l3,
one has (writing A=D_U Z, B=D_U^2 Z)
  Z'  = A/u + (Lambda Z - A)/v,
  Z'' = B/u^2 + 2(Lambda A - B)/(uv) + (Lambda^2 Z - 2 Lambda A + B)/v^2,
hence the HIGH-ORDER EXACT CANCELLATION
  (Z')^2 - Z'' Z = (A^2 - B Z) (1/u - 1/v)^2 = (A^2 - B Z)/(u^2 v^2)
because u-v=1.  Therefore
  S_theta = (A^2 - B Z)/(u^2 v^2) - sum_i l_i (Z_{G/e}^{(i)})^2.

This script verifies the identity against R2302-A(i)'s closed form and
against brute-force enumeration, and inspects the (u,v)-coefficient structure
of A^2-BZ, which is the route to a proof for ALL (l1,l2,l3).

Output: research/cert/r2303_theta_euler.json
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


def euler_S(lens):
    u, v = 1 + t, t
    U = [u ** L for L in lens]
    T = [v ** L for L in lens]
    l = list(lens)
    Lam = sum(l)
    Z = sp.expand(U[0] * U[1] * U[2] - U[0] * T[1] * T[2]
                  - U[1] * T[0] * T[2] - U[2] * T[0] * T[1]
                  + 2 * T[0] * T[1] * T[2])
    A = sp.expand(sum(l[i] * U[i] * (U[j] * U[k] - T[j] * T[k])
                      for i in range(3)
                      for j, k in [([x for x in range(3) if x != i][0],
                                    [x for x in range(3) if x != i][1])]))
    B = sp.expand(Lam ** 2 * U[0] * U[1] * U[2]
                  - sum(l[i] ** 2 * U[i] * T[j] * T[k]
                        for i in range(3)
                        for j, k in [([x for x in range(3) if x != i][0],
                                      [x for x in range(3) if x != i][1])]))
    Ze = []
    for i in range(3):
        j, k = [x for x in range(3) if x != i]
        Ze.append(sp.expand(T[i] / v * (-U[j] * T[k] - T[j] * U[k]
                                         + 2 * T[j] * T[k])
                             + U[i] / u * (U[j] * U[k] - T[j] * T[k])))
    S = sp.cancel((A ** 2 - B * Z) / (u ** 2 * v ** 2)
                  - sum(l[i] * Ze[i] ** 2 for i in range(3)))
    return sp.expand(S), sp.factor(A ** 2 - B * Z)


def brute_total(lens):
    E, nv = build_theta(lens)
    m = len(E)
    masks = forest_masks(E, nv)
    total = 0
    for e, f in combinations(range(m), 2):
        R = rayleigh(E, nv, masks, e, f, m)
        total += 2 * sp.expand(sum(c * t ** sum(kk) for kk, c in R.items()))
    return sp.expand(total)


def main():
    out = []
    for lens in [(1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2), (1, 2, 3),
                 (2, 2, 3), (1, 3, 3), (2, 3, 3), (3, 3, 3), (2, 3, 4),
                 (3, 3, 4), (2, 4, 4)]:
        S_euler, ABZ = euler_S(lens)
        _, S_ref = theta_closed(lens)
        r1 = sp.simplify(S_euler - S_ref)
        r2 = sp.simplify(S_euler - brute_total(lens))
        rec = {"lens": list(lens),
               "euler_vs_closed_residual": str(r1),
               "euler_vs_brute_residual": str(r2),
               "exact": r1 == 0 and r2 == 0,
               "S_all_coeffs_nonnegative":
                   all(c >= 0 for c in sp.Poly(S_euler, t).all_coeffs()),
               "ABZ_factor_head": str(ABZ)[:200]}
        out.append(rec)
        print(json.dumps({k: v for k, v in rec.items()
                          if k != "ABZ_factor_head"}), flush=True)
    summary = {"cases": len(out),
               "all_exact": all(r["exact"] for r in out),
               "all_nonnegative": all(r["S_all_coeffs_nonnegative"] for r in out)}
    p = os.path.join(HERE, "r2303_theta_euler.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh,
                  ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
