# -*- coding: utf-8 -*-
"""R2302b: search for an EXACT INDUCTION that upgrades R2302-A(i)'s finite
coefficient-positivity gate to a theorem for all path lengths.

Given the exact closed form S_theta(a,b,c) of r2302_theta_closed.py, test
whether extending one path (c -> c+1) multiplies S by a nonnegative-coefficient
polynomial lambda(t) up to a nonnegative-coefficient remainder:

    S(a,b,c+1) = lambda(t) S(a,b,c) + R(t),   lambda, R coeff >=0.

If a single lambda works for every (a,b) tested and c up to 8, this is strong
evidence (and, with the algebraic derivation of Z_theta's u/T linear form, the
basis of a proof by induction on the longest path) that S_theta is
coefficientwise nonnegative for ALL (a,b,c).

Candidates: lambda = t^j (1+t)^k for small j,k, including the exact growth
factor suggested by the lowest-degree pattern a+b-2 (independent of c).
Output: research/cert/r2302_theta_induction.json
"""
import json
import os

import sympy as sp

from r2302_theta_closed import theta_closed

HERE = os.path.dirname(os.path.abspath(__file__))
t = sp.symbols("t", positive=True)


def coeffs(p):
    return sp.Poly(sp.expand(p), t).all_coeffs()


def nonneg(p):
    c = coeffs(p)
    return all(x >= 0 for x in c), len(c), str(min(c)) if c else "0"


def main():
    out = {"pairs": [], "candidates": []}
    candidates = []
    for j in range(0, 3):
        for k in range(0, 5):
            candidates.append((j, k, t ** j * (1 + t) ** k))
    # test each candidate over all (a,b) and c
    for j, k, lam in candidates:
        ok_all = True
        details = []
        for a in (1, 2, 3):
            for b in (a, min(a + 2, 5)):
                for c in range(max(b, 1), 7):
                    if a + b + c + 1 > 15:
                        continue
                    _, S0 = theta_closed((a, b, c))
                    _, S1 = theta_closed((a, b, c + 1))
                    R = sp.expand(S1 - lam * S0)
                    ok, n, mn = nonneg(R)
                    if not ok:
                        ok_all = False
                        details.append((a, b, c, mn))
                        break
                if not ok_all:
                    break
            if not ok_all:
                break
        out["candidates"].append({"j": j, "k": k, "all_nonnegative": ok_all,
                                  "first_failure": details[:1]})
        if ok_all:
            print("CANDIDATE OK", j, k, flush=True)
    good = [c for c in out["candidates"] if c["all_nonnegative"]]
    # also record direct positivity on a wider grid c<=8
    grid = []
    for a in (1, 2, 3, 4):
        for b in range(a, min(a + 3, 6)):
            for c in range(b, 9):
                if a + b + c > 16:
                    continue
                _, S = theta_closed((a, b, c))
                ok, n, mn = nonneg(S)
                grid.append({"lens": [a, b, c], "nonneg": ok,
                             "min_coeff": mn, "terms": n})
    out["summary"] = {
        "induction_candidates_tested": len(out["candidates"]),
        "induction_candidates_all_ok": [c for c in good],
        "wide_grid_cases": len(grid),
        "wide_grid_all_nonnegative": all(g["nonneg"] for g in grid),
        "wide_grid_failures": [g["lens"] for g in grid if not g["nonneg"]][:8],
    }
    out["wide_grid"] = grid
    p = os.path.join(HERE, "r2302_theta_induction.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(json.dumps(out["summary"], ensure_ascii=False)[:3000], flush=True)


if __name__ == "__main__":
    main()
