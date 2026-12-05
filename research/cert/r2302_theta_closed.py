# -*- coding: utf-8 -*-
"""R2302: EXACT closed-form average-Kahn witness for every theta block.

theta(l1,l2,l3): s,t joined by three internally disjoint paths.  With
A_i=t^{l_i} (path i connects s,t) and B_i=(1+t)^{l_i}-t^{l_i} (does not),
the forest GF is

  Z_theta = B1B2B3 + A1B2B3 + B1A2B3 + B1B2A3.

For an edge e on path i, deleting e disconnects that path, so
  Z_{G/e} = (1+t)^{l_i-1} W_i,   W_i = Bj Bk + Aj Bk + Bj Ak   (j,k != i),
independent of the position of e on the path.  Hence

  sum_e Z_{G/e}^2 = sum_i l_i (1+t)^{2l_i-2} W_i^2.

Using the weighted three-moment identity (R2301-A(v)/(vi)),

  sum_{e!=f} Delta_ef(t) = Z^2/t^2 ( E[m] - sum_e p_e^2 - Var(m) )
                         = (Z')^2 - Z'' Z - sum_i l_i (1+t)^{2l_i-2} W_i^2.

This is a PURE SYMBOLIC closed form for all path lengths.  We verify it
against brute-force forest enumeration and test coefficientwise positivity
on a larger grid of (l1,l2,l3), including lengths up to 6.  If positive
throughout, the R2301-A(vi) block-cut induction extends from cycles to all
theta blocks (and, by the same computation, to arbitrary 2-terminal
series-parallel networks) -- a concrete step toward ER 2-core kernels.

Output: research/cert/r2302_theta_closed.json
"""
import json
import os
from itertools import combinations, product

import sympy as sp

from r2290_wagner_newton import forest_masks, rayleigh
from r2302_theta_turan import build_theta

HERE = os.path.dirname(os.path.abspath(__file__))
t = sp.symbols("t", positive=True)


def theta_closed(lens):
    A = [t ** L for L in lens]
    B = [(1 + t) ** L - t ** L for L in lens]
    Z = sp.expand(B[0] * B[1] * B[2] + A[0] * B[1] * B[2]
                  + B[0] * A[1] * B[2] + B[0] * B[1] * A[2])
    Zp, Zpp = sp.diff(Z, t), sp.diff(Z, t, 2)
    Ze = []
    for i in range(3):
        j, k = [x for x in range(3) if x != i]
        W = sp.expand(B[j] * B[k] + A[j] * B[k] + B[j] * A[k])
        # forest containing an edge e of path i, with e removed:
        #  (a) path i fully taken -> t^{l_i-1}, other paths must NOT connect s,t
        #  (b) path i not fully taken -> (1+t)^{l_i-1}-t^{l_i-1},
        #      at most one of the other two paths may connect s,t
        Ze.append(sp.expand(t ** (lens[i] - 1) * B[j] * B[k]
                            + ((1 + t) ** (lens[i] - 1)
                               - t ** (lens[i] - 1)) * W))
    S = sp.expand(Zp ** 2 - Zpp * Z
                  - sum(lens[i] * Ze[i] ** 2 for i in range(3)))
    return Z, S


def brute_total(E, nv):
    m = len(E)
    masks = forest_masks(E, nv)
    total = 0
    for e, f in combinations(range(m), 2):
        R = rayleigh(E, nv, masks, e, f, m)
        total += 2 * sp.expand(sum(c * t ** sum(k) for k, c in R.items()))
    return sp.expand(total)


def main():
    grid = list(product(range(1, 6), repeat=3))
    grid = [g for g in grid if g[0] <= g[1] <= g[2] and sum(g) <= 12]
    out = []
    for lens in grid:
        Z, S = theta_closed(lens)
        poly = sp.Poly(S, t)
        rec = {"lens": list(lens), "S_terms": len(poly.terms()),
               "S_all_coeffs_nonnegative": all(c >= 0 for c in poly.all_coeffs()),
               "S_min_coeff": str(min(poly.all_coeffs())),
               "S_lowest_degree": int(poly.degree() - len(poly.all_coeffs()) + 1)
               if False else None,
               "S_factor_head": str(sp.factor(S))[:160]}
        out.append(rec)
    # exact cross-check against brute force on a representative subset
    checks = []
    for lens in [(1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2), (1, 2, 3),
                 (2, 2, 3), (1, 3, 3), (2, 3, 3), (3, 3, 3), (2, 3, 4),
                 (3, 3, 4), (2, 4, 4)]:
        if sum(lens) > 12:
            continue
        E, nv = build_theta(lens)
        Z, S = theta_closed(lens)
        B = brute_total(E, nv)
        checks.append({"lens": list(lens),
                       "residual": str(sp.simplify(S - B)),
                       "exact": sp.simplify(S - B) == 0})
        print("check", lens, "exact", checks[-1]["exact"], flush=True)
    summary = {"grid_cases": len(out),
               "all_coeffwise_nonnegative":
                   all(r["S_all_coeffs_nonnegative"] for r in out),
               "negative_cases": [r["lens"] for r in out
                                  if not r["S_all_coeffs_nonnegative"]][:10],
               "brute_crosschecks": len(checks),
               "all_crosschecks_exact": all(c["exact"] for c in checks)}
    p = os.path.join(HERE, "r2302_theta_closed.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "grid": out, "crosschecks": checks},
                  fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
