# -*- coding: utf-8 -*-
"""R2301h: ALL-L closed form of the cycle Turán certificate, plus 1-sum diagnosis.

Closed form (proved by exact algebra in the doc):
  Z_L = (1+t)^L - t^L,
  Z_L' = L[(1+t)^{L-1} - t^{L-1}],
  Z_L''= L(L-1)[(1+t)^{L-2} - t^{L-2}],
  R_L := (L-1)/L (Z')^2 - Z'' Z
       = L(L-1) [ t(1+t)^{2L-3} + t^{L-2}(1+t)^{L-2} ]
which has ALL coefficients positive for every L>=2.  Hence the cycle-block
average-Kahn witness is an explicit all-positive polynomial for every length.

Also diagnose the (5,6) 1-sum residual of r2301_cactus_v2.py: check whether a
cross-block edge pair really has Q=0, and factor the residual.

Output: research/cert/r2301_turan_closed.json
"""
import json
import os
from itertools import combinations

import sympy as sp

from r2290_wagner_newton import forest_masks, rayleigh

HERE = os.path.dirname(os.path.abspath(__file__))
t = sp.symbols("t", positive=True)


def check_L(L):
    Z = (1 + t) ** L - t ** L
    Zp, Zpp = sp.diff(Z, t), sp.diff(Z, t, 2)
    lhs = sp.expand(sp.Rational(L - 1, L) * Zp ** 2 - Zpp * Z)
    # exact cancellation: (1+t)^{2L-2} - (1+t)^{L-2}(1+t)^L = 0 and
    # t^{2L-2} - t^{L-2} t^L = 0 leave only u^{L-2}v^{L-2}(u-v)^2 with u-v=1.
    rhs = sp.expand(L * (L - 1) * t ** (L - 2) * (1 + t) ** (L - 2))
    return {"L": L, "identity_residual": str(sp.simplify(lhs - rhs)),
            "exact": sp.simplify(lhs - rhs) == 0,
            "rhs_all_coeffs_nonnegative":
                all(c >= 0 for c in sp.Poly(rhs, t).all_coeffs()),
            "ncross_terms": len(sp.Poly(rhs, t).terms())}


def cross_block_Q(L1, L2):
    E = [(i, (i + 1) % L1) for i in range(L1)]
    off = L1
    edges2 = [(0, off)]
    for j in range(L2 - 2):
        edges2.append((off + j, off + j + 1))
    edges2.append((off + L2 - 2, 0))
    G = E + edges2
    nv = off + L2 - 1
    m = len(G)
    masks = forest_masks(G, nv)
    out = []
    for e in (0, 1):
        for f in (L1, L1 + 1):
            R = rayleigh(G, nv, masks, e, f, m)
            p = sp.expand(sum(c * t ** sum(k) for k, c in R.items()))
            out.append({"e": e, "f": f, "Q": str(p), "is_zero": p == 0})
    return {"L1": L1, "L2": L2, "m": m, "nv": nv, "cross_pairs": out}


def main():
    out = {"closed_form": [], "diagnosis": []}
    for L in range(3, 16):
        r = check_L(L)
        out["closed_form"].append(r)
        if not r["exact"] or not r["rhs_all_coeffs_nonnegative"]:
            print("FAIL L", L, r, flush=True)
    print("closed form all exact",
          all(r["exact"] for r in out["closed_form"]), flush=True)
    for pair in ((3, 3), (4, 5), (5, 6)):
        d = cross_block_Q(*pair)
        out["diagnosis"].append(d)
        print("cross", pair, [x["is_zero"] for x in d["cross_pairs"]],
              flush=True)
    p = os.path.join(HERE, "r2301_turan_closed.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
