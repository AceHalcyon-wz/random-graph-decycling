"""R2290j: Wagner certificates from MONOMIAL-SHIFTED binomial squares.

Candidate shape (exactly Wagner's 'monomial times a square'):
    w^delta (w^p - w^q)^2 = w^{2p+delta} + w^{2q+delta} - 2 w^{p+q+delta},
with p,q,delta in {0,1}^m and p+q+delta = alpha, alpha a negative exponent of
the multivariate Rayleigh difference N.  Both positive exponents must already
occur in supp(N) with positive coefficient (budget).  An LP chooses rational
lambda >= 0 so that N - sum lambda_i * (candidate) has no negative coefficient;
the solution is rationalised on a dyadic grid and verified exactly with
Fractions.  Feasibility = explicit rational Wagner SOS certificate for that
edge pair at all positive edge weights.

Output: research/cert/r2290_shifted_binomial.json
"""
import json
import os
from fractions import Fraction
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog

from r2290_square_cert import class_gfs, certificate, named, stats

HERE = os.path.dirname(os.path.abspath(__file__))


def decompose(alpha, m):
    """yield (p,q,delta) 0/1 vectors with p+q+delta=alpha, p != q."""
    choices = []
    for x in alpha:
        if x == 0:
            choices.append([(0, 0, 0)])
        elif x == 1:
            choices.append([(1, 0, 0), (0, 1, 0), (0, 0, 1)])
        elif x == 2:
            choices.append([(1, 1, 0), (1, 0, 1), (0, 1, 1)])
        else:
            return
    for tup in product(*choices):
        p = tuple(t[0] for t in tup)
        q = tuple(t[1] for t in tup)
        d = tuple(t[2] for t in tup)
        if p != q:
            yield p, q, d


def add2(a, b):
    return tuple(a[i] + b[i] for i in range(len(a)))


def shifted_lp(N, m, max_cands=60000):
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
            key = (p, q, d)
            if key in seen:
                continue
            seen.add(key)
            cands.append((alpha, kp, kq, p, q, d))
            if len(cands) >= max_cands:
                break
        if len(cands) >= max_cands:
            break
    if not cands:
        return {"feasible": False, "reason": "no candidates", "nneg": len(neg)}
    alphas = sorted(set(N) | {k for c in cands for k in c[1:3]})
    aidx = {k: i for i, k in enumerate(alphas)}
    A = np.zeros((len(alphas), len(cands)), dtype=float)
    for j, (alpha, kp, kq, _, _, _) in enumerate(cands):
        A[aidx[kp], j] += 1
        A[aidx[kq], j] += 1
        A[aidx[alpha], j] -= 2
    b = np.array([N.get(k, 0) for k in alphas], dtype=float)
    res = linprog(np.ones(len(cands)), A_ub=A, b_ub=b, bounds=(0, None),
                  method="highs")
    if not res.success:
        return {"feasible": False, "reason": res.message, "nneg": len(neg),
                "ncands": len(cands), "nconst": len(alphas)}
    lamf = res.x
    for D in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 4096):
        lam = [Fraction(int(round(x * D)), D) for x in lamf]
        rem = {k: Fraction(N.get(k, 0)) for k in alphas}
        for j, (alpha, kp, kq, _, _, _) in enumerate(cands):
            if lam[j] == 0:
                continue
            rem[kp] -= lam[j]
            rem[kq] -= lam[j]
            rem[alpha] += 2 * lam[j]
        if all(v >= 0 for v in rem.values()):
            used = []
            for j, (alpha, kp, kq, p, q, d) in enumerate(cands):
                if lam[j] > 0:
                    used.append({"lambda": str(lam[j]), "p": list(p),
                                 "q": list(q), "delta": list(d),
                                 "alpha": list(alpha)})
            return {"feasible": True, "nneg": len(neg), "ncands": len(cands),
                    "nconst": len(alphas), "den": D, "nsquares": len(used),
                    "remainder_terms": sum(1 for v in rem.values() if v > 0),
                    "certificate": used}
    return {"feasible": False, "reason": "rationalisation failed",
            "nneg": len(neg), "ncands": len(cands)}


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
        N = certificate(gf, m - 2)["N"]
        r = shifted_lp(N, m - 2)
        out[name] = {"m": m, "pair": [e, f], "N": stats(N), "shifted": r}
        print(name, "feas=", r.get("feasible"), "nneg=", r.get("nneg"),
              "ncands=", r.get("ncands"), "nsq=", r.get("nsquares"),
              "reason=", str(r.get("reason", ""))[:70], flush=True)
    p = os.path.join(HERE, "r2290_shifted_binomial.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
