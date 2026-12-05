"""R2290h: explicit rational Wagner certificate search in the CLASS-COUNT basis.

Instead of sparse monomial squares, use squares of signed linear combinations
of the six class-count polynomials

    z = (Z_XY, Z_Xo, Z_Yo, Z_D1, Z_D2, Z_BAD)

(with an optional monomial multiplier w^delta).  These are graph-theoretic
polynomials whose squares absorb large families of multivariate monomials at
once; (Z_D1 - Z_D2)^2 is the Choe square of R1192-A and is one candidate.

LP: find lambda_i >= 0 such that

    N - sum_i lambda_i * w^{delta_i} * Q_i(z)^2

has NO negative coefficient in Z[w_e].  Rationalise lambda on a dyadic grid
and re-verify the identity exactly with Fractions.  A feasible instance is an
explicit monomial-times-square (Wagner) certificate, hence a proof of
pairwise negative correlation at ALL positive edge weights for that pair.

Output: research/cert/r2290_struct_squares.json
"""
import json
import os
from fractions import Fraction
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog

from r2290_square_cert import (class_gfs, certificate, named, stats, pmul,
                               padd, pscale)
from r2290_gram_lp import basis_from_support

HERE = os.path.dirname(os.path.abspath(__file__))
CNAMES = ("XY", "Xo", "Yo", "D1", "D2", "BAD")


def shifts_for(poly, supp, m, maxdelta=1):
    """monomial multipliers: delta = 0, unit vectors, and short beta-alpha shifts.

    No per-candidate support filter: the LP itself enforces that the TOTAL
    remainder has no negative coefficient at any exponent (including exponents
    outside supp(N)), so cross-cancellation between candidates is allowed.
    """
    cand = {(0,) * m}
    for i in range(m):
        d = [0] * m
        d[i] = 1
        cand.add(tuple(d))
    pos = [k for k, v in poly.items() if v > 0]
    extra = []
    for alpha in pos[:12]:
        for beta in list(supp)[:40]:
            d = tuple(beta[i] - alpha[i] for i in range(m))
            if all(0 <= x <= maxdelta for x in d) and d not in cand:
                extra.append(d)
    for d in extra[:12]:
        cand.add(d)
    return sorted(cand)


def shift_poly(poly, d, m):
    return {tuple(k[i] + d[i] for i in range(m)): v for k, v in poly.items() if v}


def struct_lp(gf, N, m, max_support=3, max_cands=4000, maxdelta=1):
    z = [gf[c] for c in CNAMES]
    supp = set(N.keys())
    # signed linear combinations of class-count polynomials
    combos = []
    for r in (1, 2, 3):
        if r > max_support:
            break
        for S in combinations(range(6), r):
            for signs in product((1, -1), repeat=r):
                if signs[0] != 1:
                    continue
                Q = {}
                for idx, s in zip(S, signs):
                    Q = padd(Q, pscale(z[idx], s))
                if Q:
                    combos.append((S, signs, Q))
    cands = []
    for S, signs, Q in combos:
        q2 = pmul(Q, Q, m)
        for d in shifts_for(q2, supp, m, maxdelta=maxdelta):
            p = shift_poly(q2, d, m) if any(d) else q2
            cands.append((S, signs, d, p))
            if len(cands) >= max_cands:
                break
        if len(cands) >= max_cands:
            break
    if not cands:
        return {"feasible": False, "reason": "no candidates", "nQ": len(combos)}
    alphas = sorted(supp | {k for _, _, _, p in cands for k in p})
    aidx = {k: i for i, k in enumerate(alphas)}
    A = np.zeros((len(alphas), len(cands)), dtype=float)
    for j, (_, _, _, p) in enumerate(cands):
        for k, v in p.items():
            A[aidx[k], j] = v
    b = np.array([N.get(k, 0) for k in alphas], dtype=float)
    res = linprog(np.ones(len(cands)), A_ub=A, b_ub=b, bounds=(0, None),
                  method="highs")
    if not res.success:
        return {"feasible": False, "reason": res.message, "nQ": len(combos),
                "ncands": len(cands), "nconst": len(alphas)}
    lamf = res.x
    for D in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 4096):
        lam = [Fraction(int(round(x * D)), D) for x in lamf]
        rem = {k: Fraction(N.get(k, 0)) for k in alphas}
        for j, (_, _, _, p) in enumerate(cands):
            if lam[j] == 0:
                continue
            for k, v in p.items():
                rem[k] -= lam[j] * v
        if all(v >= 0 for v in rem.values()):
            used = []
            for j, (S, signs, d, _) in enumerate(cands):
                if lam[j] > 0:
                    used.append({"lambda": str(lam[j]),
                                 "classes": [CNAMES[i] for i in S],
                                 "signs": list(signs), "delta": list(d)})
            return {"feasible": True, "nQ": len(combos), "ncands": len(cands),
                    "nconst": len(alphas), "den": D, "nsquares": len(used),
                    "remainder_terms": sum(1 for v in rem.values() if v > 0),
                    "certificate": used}
    return {"feasible": False, "reason": "rationalisation failed",
            "nQ": len(combos), "ncands": len(cands)}


def main():
    out = {}
    for name, E in named().items():
        m = len(E)
        if m > 12:
            continue
        nv = max(max(e) for e in E) + 1
        pairs = [(i, j) for i, j in combinations(range(m), 2)
                 if len(set(E[i]) | set(E[j])) == 4]
        if not pairs:
            continue
        e, f = pairs[0]
        H = [E[k] for k in range(m) if k not in (e, f)]
        gf = class_gfs(H, nv, (E[e][0], E[e][1], E[f][0], E[f][1]))
        N = certificate(gf, m - 2)["N"]
        r = struct_lp(gf, N, m - 2)
        out[name] = {"m": m, "pair": [e, f], "N": stats(N), "struct": r}
        print(name, "feas=", r.get("feasible"), "ncands=", r.get("ncands"),
              "nsq=", r.get("nsquares"), "reason=", str(r.get("reason", ""))[:70],
              flush=True)
    p = os.path.join(HERE, "r2290_struct_squares.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
