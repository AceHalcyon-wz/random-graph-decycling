"""R2290e: exact rational Wagner certificate by a cone of sparse rank-one squares.

Candidate squares:  Q = sum_{gamma in S} eps_gamma w^gamma,  S subset B,
|B| <= 3, eps in {+1,-1}, B = all 0/1 exponent vectors gamma with 2 gamma in
supp(P).  The LP chooses lambda_Q >= 0 so that

    P - sum_Q lambda_Q Q^2   has NO negative coefficient,

i.e. P = sum_Q lambda_Q Q^2 + (monomialwise nonnegative remainder).  This is
an exact monomial-times-square (Wagner) certificate with rational data.
The LP is rationalised and re-verified exactly with Fractions.

Output: research/cert/r2290_rankone_lp.json
"""
import json
import os
from fractions import Fraction
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog

from r2290_gram_lp import basis_from_support
from r2290_square_cert import class_gfs, certificate, named, stats

HERE = os.path.dirname(os.path.abspath(__file__))


def square_poly(S, eps, m):
    p = {}
    for i, gi in enumerate(S):
        for j in range(i, len(S)):
            gj = S[j]
            key = tuple(gi[k] + gj[k] for k in range(m))
            coef = eps[i] * eps[j] * (1 if i == j else 2)
            p[key] = p.get(key, 0) + coef
    return {k: v for k, v in p.items() if v}


def rankone_lp(P, m, max_support=3, max_candidates=20000):
    B = basis_from_support(P, m)
    supp = set(P.keys())
    cands = []
    for r in (2, 3, 4):
        if r > max_support:
            break
        for S in combinations(B, r):
            # every diagonal monomial 2*gamma must already be in supp(P)
            if any(tuple(2 * x for x in g) not in supp for g in S):
                continue
            for signs in product((1, -1), repeat=r):
                if signs[0] != 1:   # global sign is irrelevant
                    continue
                q2 = square_poly(S, signs, m)
                if any(k not in supp for k, v in q2.items() if v > 0):
                    continue
                cands.append((S, signs, q2))
                if len(cands) >= max_candidates:
                    break
            if len(cands) >= max_candidates:
                break
        if len(cands) >= max_candidates:
            break
    if not cands:
        return {"feasible": False, "reason": "no candidates", "basis": len(B)}
    alphas = sorted(supp | {k for _, _, q2 in cands for k in q2})
    A = np.zeros((len(alphas), len(cands)), dtype=float)
    for j, (_, _, q2) in enumerate(cands):
        for k, v in q2.items():
            A[alphas.index(k), j] = v
    b = np.array([P.get(k, 0) for k in alphas], dtype=float)
    res = linprog(np.ones(len(cands)), A_ub=A, b_ub=b, bounds=(0, None),
                  method="highs")
    if not res.success:
        return {"feasible": False, "reason": res.message, "basis": len(B),
                "ncands": len(cands)}
    lamf = res.x
    for D in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        lam = [Fraction(int(round(x * D)), D) for x in lamf]
        rem = {k: Fraction(P.get(k, 0)) for k in alphas}
        for j, (_, _, q2) in enumerate(cands):
            if lam[j] == 0:
                continue
            for k, v in q2.items():
                rem[k] -= lam[j] * v
        if all(v >= 0 for v in rem.values()):
            used = []
            for j, (S, signs, _) in enumerate(cands):
                if lam[j] > 0:
                    used.append({"lambda": str(lam[j]),
                                 "monomials": [list(x) for x in S],
                                 "signs": list(signs)})
            return {"feasible": True, "basis": len(B), "ncands": len(cands),
                    "nsquares": len(used), "den": D,
                    "remainder_terms": sum(1 for v in rem.values() if v > 0),
                    "certificate": used}
    return {"feasible": False, "reason": "rationalisation failed",
            "basis": len(B), "ncands": len(cands)}


def main():
    out = {}
    for name, E in named().items():
        m = len(E)
        if m > 13:
            continue
        nv = max(max(e) for e in E) + 1
        pairs = [(i, j) for i, j in combinations(range(m), 2)
                 if len(set(E[i]) | set(E[j])) == 4]
        if not pairs:
            continue
        e, f = pairs[0]
        H = [E[k] for k in range(m) if k not in (e, f)]
        gf = class_gfs(H, nv, (E[e][0], E[e][1], E[f][0], E[f][1]))
        P = certificate(gf, m - 2)["N"]
        r = rankone_lp(P, m - 2)
        out[name] = {"m": m, "pair": [e, f], "P": stats(P), "rankone": r}
        print(name, "feasible=", r.get("feasible"), "basis=", r.get("basis"),
              "ncands=", r.get("ncands"), "nsq=", r.get("nsquares"),
              "reason=", r.get("reason", ""), flush=True)
    p = os.path.join(HERE, "r2290_rankone_lp.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
