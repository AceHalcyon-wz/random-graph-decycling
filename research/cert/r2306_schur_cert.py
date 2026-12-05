# -*- coding: utf-8 -*-
"""R2306: search Liu-type certificates with SCHUR CUBIC kernels on K5.

Liu arXiv:2611.00100v2 uses
    P = R + (1/K) sum_nu Av_H(W_nu B_nu),
with B_nu = p_nu^2 OR the Schur cubic
    S3(u,v,w) = u^3+v^3+w^3+3uvw - (u^2v+u^2w+v^2u+v^2w+w^2u+w^2v) >= 0
for u,v,w >= 0.  Our earlier LP searches (R2290/R2300) used only squares and
were infeasible on K5/K33/Q3.  Schur cubics are a DIFFERENT nonnegative kernel
with negative coefficients, so they can absorb negative coefficients of Delta.

Here, on the K5 disjoint-edge pair (uniform weight t), we solve the LP
    Delta(t) - sum_nu lambda_nu S3(t^a,t^b,t^c) >= coeff 0, lambda_nu >= 0,
over all exponent triples (a,b,c) with 0 <= a <= b <= c <= CMAX, then
rationalise lambda on a dyadic grid and verify EXACTLY with Fractions.
A feasible solution is an explicit rational Liu-type certificate, i.e. a
value-level (indeed coefficient-level) proof of pairwise Kahn on K5, beyond
Erickson's series-parallel theorem.

Output: research/cert/r2306_schur_cert.json
"""
import json
import os
from fractions import Fraction
from itertools import combinations, combinations_with_replacement

import numpy as np
import sympy as sp
from scipy.optimize import linprog

from r2290_wagner_newton import forest_masks, rayleigh
from r2290_square_cert import named

HERE = os.path.dirname(os.path.abspath(__file__))
t = sp.symbols("t", positive=True)


def S3_poly(a, b, c):
    u, v, w = t ** a, t ** b, t ** c
    p = sp.expand(u ** 3 + v ** 3 + w ** 3 + 3 * u * v * w
                  - (u ** 2 * v + u ** 2 * w + v ** 2 * u + v ** 2 * w
                     + w ** 2 * u + w ** 2 * v))
    return sp.Poly(p, t)


def delta_univariate(E, nv, e, f):
    m = len(E)
    masks = forest_masks(E, nv)
    R = rayleigh(E, nv, masks, e, f, m)
    p = sp.expand(sum(int(c) * t ** sum(k) for k, c in R.items()))
    return sp.Poly(p, t)


def solve(D, cmax=6):
    cand = []
    for a, b, c in combinations_with_replacement(range(cmax + 1), 3):
        q = S3_poly(a, b, c)
        if q.as_expr() == 0:
            continue
        cand.append((a, b, c, q))
    dmax = max(D.degree(), max(q.degree() for _, _, _, q in cand))
    A = np.zeros((dmax + 1, len(cand)), dtype=float)
    bvec = np.zeros(dmax + 1, dtype=float)
    for k, cf in zip(range(D.degree() + 1), D.all_coeffs()[::-1]):
        bvec[k] = int(cf)
    for j, (_, _, _, q) in enumerate(cand):
        for k, cf in zip(range(q.degree() + 1), q.all_coeffs()[::-1]):
            A[k, j] = int(cf)
    # A lambda <= b  (since Delta - A lambda >= 0 coefficientwise)
    c = np.zeros(len(cand))
    res = linprog(c, A_ub=A, b_ub=bvec, bounds=(0, None), method="highs")
    if not res.success:
        return {"lp_success": False, "reason": res.message,
                "candidates": len(cand)}
    lamf = res.x
    for den in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        lam = [Fraction(int(round(x * den)), den) for x in lamf]
        rem = [Fraction(int(bvec[k])) for k in range(dmax + 1)]
        for j, (_, _, _, q) in enumerate(cand):
            if lam[j] == 0:
                continue
            for k, cf in zip(range(q.degree() + 1), q.all_coeffs()[::-1]):
                rem[k] -= lam[j] * int(cf)
        if all(x >= 0 for x in rem):
            used = [{"a": cand[j][0], "b": cand[j][1], "c": cand[j][2],
                     "lambda": str(lam[j])} for j in range(len(cand))
                    if lam[j] > 0]
            return {"lp_success": True, "den": den,
                    "certificate": used, "n_used": len(used),
                    "remainder_min": str(min(rem)),
                    "candidates": len(cand),
                    "remainder_all_nonnegative": True}
    return {"lp_success": True, "rationalisation_failed": True,
            "candidates": len(cand)}


def main():
    E = named()["K5"]
    nv = max(max(x) for x in E) + 1
    pr = [(i, j) for i, j in combinations(range(len(E)), 2)
          if len(set(E[i]) | set(E[j])) == 4]
    e, f = pr[0]
    D = delta_univariate(E, nv, e, f)
    out = {"name": "K5", "e": e, "f": f,
           "Delta_degree": D.degree(),
           "Delta_negative_coefficients":
               sum(1 for x in D.all_coeffs() if x < 0),
           "Delta_coeffs": [int(x) for x in D.all_coeffs()]}
    for cmax in (4, 5, 6, 7):
        r = solve(D, cmax)
        out["cmax_%d" % cmax] = r
        print("cmax", cmax, "success", r.get("lp_success"),
              "used", r.get("n_used"), flush=True)
        if r.get("remainder_all_nonnegative") and r.get("n_used", 0) > 0:
            break
    p = os.path.join(HERE, "r2306_schur_cert.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
