# -*- coding: utf-8 -*-
"""R2302 (probe): extend the block-cut-tree Turan certificate to theta blocks.

theta(a,b,c): vertices s=0,t=1 joined by three internally disjoint paths of
lengths a,b,c.  A forest of theta has AT MOST ONE path connecting s,t (two
would create a cycle), hence with A_i=t^{len_i} (whole path taken) and
B_i=(1+t)^{len_i}-t^{len_i} (s,t not connected through path i):

   Z_theta = B1 B2 B3 + A1 B2 B3 + B1 A2 B3 + B1 B2 A3.

This is an exact closed form with nonnegative coefficients.  We test whether
S_theta(t) := sum_{e!=f} Delta_ef(t) is coefficientwise nonnegative (the
average-Kahn witness for a theta block).  If so, the R2301-A(vi) block-cut
induction extends from cycles to ALL blocks that are cycles or thetas, i.e.
to a strictly larger family of 2-separable kernels.

All computations are exact integer/symbolic (sympy), no sampling.
Output: research/cert/r2302_theta_turan.json
"""
import json
import os
from itertools import combinations

import sympy as sp

from r2290_wagner_newton import forest_masks, rayleigh

HERE = os.path.dirname(os.path.abspath(__file__))
t = sp.symbols("t", positive=True)


def build_theta(lens):
    E = []
    next_v = 2
    for L in lens:
        prev = 0
        for j in range(L - 1):
            E.append((prev, next_v))
            prev = next_v
            next_v += 1
        E.append((prev, 1))
    return E, next_v


def Z_closed(lens):
    A = [t ** L for L in lens]
    B = [(1 + t) ** L - t ** L for L in lens]
    return sp.expand(B[0] * B[1] * B[2] + A[0] * B[1] * B[2]
                     + B[0] * A[1] * B[2] + B[0] * B[1] * A[2])


def brute_sum(E, nv):
    m = len(E)
    masks = forest_masks(E, nv)
    Zb = sp.expand(sum(t ** bin(a).count("1") for a in masks))
    total = 0
    for e, f in combinations(range(m), 2):
        R = rayleigh(E, nv, masks, e, f, m)
        total += 2 * sp.expand(sum(c * t ** sum(k) for k, c in R.items()))
    return sp.expand(total), Zb


def moments(Z):
    Em = sp.cancel(t * sp.diff(Z, t) / Z)
    Vm = sp.cancel(t * sp.diff(Em, t))
    return Em, Vm


def main():
    cases = [(1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2), (1, 2, 3),
             (2, 2, 3), (1, 3, 3), (2, 3, 3), (3, 3, 3)]
    out = []
    for lens in cases:
        E, nv = build_theta(lens)
        Zf = Z_closed(lens)
        S, Zb = brute_sum(E, nv)
        rec = {"lens": list(lens), "m_edges": len(E), "nv": nv,
               "Z_closed_minus_brute": str(sp.simplify(Zf - Zb)),
               "Z_identity_exact": sp.simplify(Zf - Zb) == 0,
               "S_all_coeffs_nonnegative":
                   all(c >= 0 for c in sp.Poly(S, t).all_coeffs()),
               "S_min_coeff": str(min(sp.Poly(S, t).all_coeffs())),
               "S_terms": len(sp.Poly(S, t).terms()),
               "S_factor": str(sp.factor(S))[:300]}
        out.append(rec)
        print(json.dumps(rec, ensure_ascii=False), flush=True)
    summary = {"cases": len(out),
               "all_Z_closed_exact": all(r["Z_identity_exact"] for r in out),
               "all_S_coeffwise_nonnegative":
                   all(r["S_all_coeffs_nonnegative"] for r in out)}
    p = os.path.join(HERE, "r2302_theta_turan.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh,
                  ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
