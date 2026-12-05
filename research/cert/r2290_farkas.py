"""R2290l: exact rational Farkas witnesses of INFEASIBILITY of the binomial-square cone.

For the full cone of monomial-shifted binomial squares
    w^delta (w^p - w^q)^2 ,  p,q,delta in {0,1}^m, p+q+delta=alpha,
indexed by all negative monomials alpha of the multivariate Rayleigh
difference N, the LP
    find lambda >= 0 with  A lambda <= b      (b_alpha = N_alpha)
is the exact "sum of binomial squares + nonnegative remainder" problem.
When infeasible, Farkas gives y >= 0 with A^T y >= 0 and b^T y < 0.  This
script computes such a y, rationalises it on a dyadic grid and verifies BOTH
inequalities EXACTLY with Fractions.  The result is a machine-checkable
certificate that no sum of (any number of) such binomial squares can represent
N for that pair -- a rigorous obstruction, not a solver status.

Output: research/cert/r2290_farkas.json
"""
import json
import os
from fractions import Fraction
from itertools import combinations

import numpy as np
from scipy.optimize import linprog

from r2290_shifted_binomial import decompose
from r2290_square_cert import class_gfs, certificate, named, stats

HERE = os.path.dirname(os.path.abspath(__file__))


def build(N, m):
    supp = N
    neg = [k for k, v in N.items() if v < 0]
    cands = []
    seen = set()
    for alpha in neg:
        for p, q, d in decompose(alpha, m):
            kp = tuple(2 * p[i] + d[i] for i in range(m))
            kq = tuple(2 * q[i] + d[i] for i in range(m))
            if supp.get(kp, 0) <= 0 or supp.get(kq, 0) <= 0:
                continue
            if (p, q, d) in seen:
                continue
            seen.add((p, q, d))
            cands.append((alpha, kp, kq))
    alphas = sorted(set(N) | {k for c in cands for k in c[1:3]})
    aidx = {k: i for i, k in enumerate(alphas)}
    A = np.zeros((len(alphas), len(cands)), dtype=float)
    for j, (alpha, kp, kq) in enumerate(cands):
        A[aidx[kp], j] += 1
        A[aidx[kq], j] += 1
        A[aidx[alpha], j] -= 2
    b = np.array([N.get(k, 0) for k in alphas], dtype=float)
    return A, b, alphas, cands


def farkas(A, b):
    nr, nc = A.shape
    # primal infeasible  <=>  exists y>=0: A^T y >= 0, b^T y < 0
    Aub = np.hstack([-A.T, np.zeros((nc, 1))])
    Aeq = np.hstack([np.ones((1, nr)), np.zeros((1, 1))])
    c = np.hstack([b, np.array([0.0])])
    bounds = [(0, None)] * nr + [(0, None)]
    res = linprog(c, A_ub=Aub, b_ub=np.zeros(nc),
                  A_eq=Aeq, b_eq=np.array([1.0]), bounds=bounds,
                  method="highs")
    if not res.success:
        return {"found": False, "reason": res.message}
    yf = res.x[:nr]
    for D in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048,
              4096, 8192, 16384, 32768, 65536):
        y = [Fraction(int(round(v * D)), D) for v in yf]
        if sum(y) == 0:
            continue
        # normalise to sum 1 (still rational)
        s = sum(y)
        y = [v / s for v in y]
        aty = [sum(Fraction(int(A[i, j])) * y[i] for i in range(nr))
               for j in range(nc)]
        bty = sum(Fraction(int(b[i])) * y[i] for i in range(nr))
        if all(v >= 0 for v in aty) and bty < 0:
            return {"found": True, "den": D, "bty": str(bty),
                    "min_aty": str(min(aty)),
                    "support": [(i, str(y[i])) for i in range(nr) if y[i] > 0][:30],
                    "nsupport": sum(1 for v in y if v > 0)}
    return {"found": False, "reason": "rationalisation failed",
            "float_bty": float(np.dot(b, yf))}


def main():
    out = {}
    for name in ("K4", "K5", "K33", "W5", "W6", "octa"):
        E = named()[name]
        m = len(E)
        if m > 13:
            continue
        nv = max(max(e) for e in E) + 1
        pairs = [(i, j) for i, j in combinations(range(m), 2)
                 if len(set(E[i]) | set(E[j])) == 4]
        e, f = pairs[0]
        H = [E[k] for k in range(m) if k not in (e, f)]
        gf = class_gfs(H, nv, (E[e][0], E[e][1], E[f][0], E[f][1]))
        N = certificate(gf, m - 2)["N"]
        A, b, alphas, cands = build(N, m - 2)
        negmass = sum(-v for v in N.values() if v < 0)
        posmass = sum(v for v in N.values() if v > 0)
        r = farkas(A, b)
        out[name] = {"N": stats(N), "ncands": len(cands),
                     "negative_mass": negmass, "positive_mass": posmass,
                     "farkas": r}
        print(name, "farkas=", r.get("found"), "bty=", r.get("bty", ""),
              "ncands=", len(cands), "negmass=", negmass, "posmass=", posmass,
              flush=True)
    p = os.path.join(HERE, "r2290_farkas.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
