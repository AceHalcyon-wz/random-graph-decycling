# -*- coding: utf-8 -*-
"""R2302c: PAIRWISE (not averaged) coefficientwise Kahn on theta blocks.

R2302-A(i) only proves the AVERAGED quantity S_theta = sum_{e!=f} Delta_ef is
coefficientwise nonnegative.  (L) needs Delta_ef >= 0 for each pair.  Here we
compute Delta_ef(t) for EVERY edge pair of every theta(a,b,c) in the grid and
check coefficientwise nonnegativity by brute-force forest enumeration.

If every pair has nonnegative coefficients, then Kahn k=2 holds in the strong
coefficientwise sense on all theta blocks; combined with the 1-sum gluing
factorization (R2301-A(vi)) this gives pairwise Kahn on every graph whose
blocks are edges, cycles or thetas -- a strictly larger 2-separable family.

Output: research/cert/r2302_theta_pairwise.json
"""
import json
import os
from itertools import combinations, product

import sympy as sp

from r2290_wagner_newton import forest_masks, rayleigh
from r2302_theta_turan import build_theta

HERE = os.path.dirname(os.path.abspath(__file__))
t = sp.symbols("t", positive=True)


def one_case(lens):
    E, nv = build_theta(lens)
    m = len(E)
    masks = forest_masks(E, nv)
    bad = []
    worst = 0
    for e, f in combinations(range(m), 2):
        R = rayleigh(E, nv, masks, e, f, m)
        p = sp.expand(sum(c * t ** sum(k) for k, c in R.items()))
        cs = sp.Poly(p, t).all_coeffs() if p != 0 else [0]
        mn = min(cs) if cs else 0
        if mn < 0:
            bad.append({"e": e, "f": f, "min_coeff": str(mn)})
            worst = min(worst, int(mn))
    return {"lens": list(lens), "m": m, "pairs": m * (m - 1) // 2,
            "negative_pairs": len(bad), "worst_coeff": str(worst),
            "bad_sample": bad[:4]}


def main():
    grid = [g for g in product(range(1, 5), repeat=3)
            if g[0] <= g[1] <= g[2] and sum(g) <= 11]
    out = []
    for lens in grid:
        r = one_case(lens)
        out.append(r)
        print(json.dumps(r, ensure_ascii=False), flush=True)
    summary = {
        "theta_blocks": len(out),
        "pairs_tested": sum(r["pairs"] for r in out),
        "negative_pairs_total": sum(r["negative_pairs"] for r in out),
        "blocks_with_negative_pair": [r["lens"] for r in out
                                     if r["negative_pairs"] > 0][:10],
        "all_pairwise_coeffwise_nonnegative":
            all(r["negative_pairs"] == 0 for r in out),
    }
    p = os.path.join(HERE, "r2302_theta_pairwise.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh,
                  ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
