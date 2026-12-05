"""R2290o: complete 3-term (and 2-term) square cone with monomial multipliers.

Candidates:  w^delta * (eps_1 w^p + eps_2 w^q + eps_3 w^r)^2
with p,q,r in {0,1}^m distinct, eps in {+1,-1}^3 (first fixed +1), delta a
0/1 exponent vector.  A candidate is admissible iff every POSITIVE monomial of
its expansion already occurs in supp(N) with positive coefficient (otherwise
the leftover would become negative there) and at least one NEGATIVE monomial
of the expansion hits a negative monomial of N.  These are exactly all
Wagner-type certificates whose squares have at most three terms.

LP: N - sum lambda_i (candidate_i) has no negative coefficient.  If infeasible,
an exact rational Farkas vector y >= 0 with A^T y >= 0, b^T y < 0 is computed
and verified with Fractions, giving a rigorous obstruction (not a solver
status).  If feasible, the rational solution IS an explicit certificate.

Output: research/cert/r2290_trinomial.json
"""
import json
import os
from fractions import Fraction
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog

from r2290_square_cert import class_gfs, certificate, named, stats
from r2290_shifted_binomial import decompose

HERE = os.path.dirname(os.path.abspath(__file__))


def square_poly(S, eps, delta, m):
    p = {}
    for i, gi in enumerate(S):
        for j in range(i, len(S)):
            gj = S[j]
            k = tuple(gi[s] + gj[s] + delta[s] for s in range(m))
            coef = eps[i] * eps[j] * (1 if i == j else 2)
            p[k] = p.get(k, 0) + coef
    return {k: v for k, v in p.items() if v}


def candidates(N, m, max_support=3, max_cands=40000):
    supp = set(N.keys())
    negsupp = {k for k, v in N.items() if v < 0}
    # delta candidates: zero plus parities of negative exponents
    D = {(0,) * m} | {tuple(x % 2 for x in a) for a in negsupp}
    # basis per delta: gamma with 2gamma+delta a POSITIVE monomial of N
    B = {}
    for d in D:
        B[d] = [g for g in product((0, 1), repeat=m)
                if N.get(tuple(2 * g[i] + d[i] for i in range(m)), 0) > 0]
    out = []
    seen = set()
    for d, basis in B.items():
        if len(basis) < 2:
            continue
        for r in range(2, max_support + 1):
            if r > len(basis):
                continue
            for S in combinations(basis, r):
                for signs in product((1, -1), repeat=r):
                    if signs[0] != 1:
                        continue
                    q2 = square_poly(S, signs, d, m)
                    if any(k not in supp for k, v in q2.items() if v > 0):
                        continue
                    if not any(k in negsupp for k, v in q2.items() if v < 0):
                        continue
                    key = (d, S, signs)
                    if key in seen:
                        continue
                    seen.add(key)
                    out.append((d, S, signs, q2))
                    if len(out) >= max_cands:
                        return out
    return out


def solve(N, m, cands):
    alphas = sorted(set(N) | {k for _, _, _, q in cands for k in q})
    aidx = {k: i for i, k in enumerate(alphas)}
    A = np.zeros((len(alphas), len(cands)), dtype=float)
    for j, (_, _, _, q) in enumerate(cands):
        for k, v in q.items():
            A[aidx[k], j] = v
    b = np.array([N.get(k, 0) for k in alphas], dtype=float)
    res = linprog(np.ones(len(cands)), A_ub=A, b_ub=b, bounds=(0, None),
                  method="highs")
    if not res.success:
        # Farkas witness
        nr, nc = A.shape
        Aub = np.hstack([-A.T, np.zeros((nc, 1))])
        Aeq = np.hstack([np.ones((1, nr)), np.zeros((1, 1))])
        cc = np.hstack([b, np.array([0.0])])
        rr = linprog(cc, A_ub=Aub, b_ub=np.zeros(nc), A_eq=Aeq,
                     b_eq=np.array([1.0]), bounds=[(0, None)] * (nr + 1),
                     method="highs")
        fark = {"found": False, "reason": rr.message if not rr.success else "?"}
        if rr.success:
            yf = rr.x[:nr]
            for D in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024,
                      2048, 4096, 16384, 65536):
                y = [Fraction(int(round(v * D)), D) for v in yf]
                if sum(y) == 0:
                    continue
                s = sum(y)
                y = [v / s for v in y]
                aty = [sum(Fraction(int(A[i, j])) * y[i] for i in range(nr))
                       for j in range(nc)]
                bty = sum(Fraction(int(b[i])) * y[i] for i in range(nr))
                if all(v >= 0 for v in aty) and bty < 0:
                    fark = {"found": True, "bty": str(bty),
                            "min_aty": str(min(aty)),
                            "nsupport": sum(1 for v in y if v > 0)}
                    break
        return {"feasible": False, "reason": res.message,
                "ncands": len(cands), "farkas": fark}
    lamf = res.x
    for D in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 4096):
        lam = [Fraction(int(round(x * D)), D) for x in lamf]
        rem = {k: Fraction(N.get(k, 0)) for k in alphas}
        for j, (_, _, _, q) in enumerate(cands):
            if lam[j] == 0:
                continue
            for k, v in q.items():
                rem[k] -= lam[j] * v
        if all(v >= 0 for v in rem.values()):
            used = []
            for j, (d, S, signs, _) in enumerate(cands):
                if lam[j] > 0:
                    used.append({"lambda": str(lam[j]), "delta": list(d),
                                 "monomials": [list(g) for g in S],
                                 "signs": list(signs)})
            return {"feasible": True, "ncands": len(cands), "den": D,
                    "nsquares": len(used), "certificate": used}
    return {"feasible": False, "reason": "rationalisation failed",
            "ncands": len(cands)}


def main():
    out = {}
    for name in ("K4", "K5", "K33", "W5"):
        E = named()[name]
        m = len(E)
        nv = max(max(e) for e in E) + 1
        pairs = [(i, j) for i, j in combinations(range(m), 2)
                 if len(set(E[i]) | set(E[j])) == 4]
        e, f = pairs[0]
        H = [E[k] for k in range(m) if k not in (e, f)]
        gf = class_gfs(H, nv, (E[e][0], E[e][1], E[f][0], E[f][1]))
        N = certificate(gf, m - 2)["N"]
        cands = candidates(N, m - 2)
        r = solve(N, m - 2, cands)
        out[name] = {"N": stats(N), "trinomial": r}
        print(name, "ncands=", r.get("ncands"), "feas=", r.get("feasible"),
              "farkas=", r.get("farkas", {}).get("found"),
              "bty=", r.get("farkas", {}).get("bty", ""), flush=True)
    p = os.path.join(HERE, "r2290_trinomial.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
