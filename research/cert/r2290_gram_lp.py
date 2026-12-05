"""R2290d: exact rational Gram / SOS certificate search for the Rayleigh difference.

Wagner (arXiv:2610.00549 Conj. 1.3) asks for a monomial-times-square decomposition
of the arboreal-gas Rayleigh difference.  We search the stronger form

    P = v^T G v,   v = (w^gamma : gamma in B),  B subset {0,1}^m,
    G symmetric, PSD, rational, with an INTEGER-CONGRUENCE / diagonal-dominance
    witness:  G_ii >= sum_{j!=i} |G_ij|  (Gershgorin => PSD).

Then LDL^T with rational entries turns G into an explicit sum of rational
squares, i.e. an exact Wagner certificate.  The linear system
    sum_{i: 2 gamma_i = alpha} G_ii + 2 sum_{i<j: gamma_i+gamma_j = alpha} G_ij = c_alpha
is solved by LP with the diagonal-dominance inequalities, then rationalised and
verified with exact Fraction/integer arithmetic.

Output: research/cert/r2290_gram_lp.json
"""
import json
import os
from fractions import Fraction
from itertools import combinations

import numpy as np
from scipy.optimize import linprog

from r2290_square_cert import class_gfs, certificate, named, stats

HERE = os.path.dirname(os.path.abspath(__file__))


def basis_from_support(P, m):
    """all 0/1 exponent vectors gamma with 2*gamma in supp(P)."""
    supp = P.keys()
    B = []
    for alpha in supp:
        if all(x % 2 == 0 for x in alpha):
            g = tuple(x // 2 for x in alpha)
            if all(x in (0, 1) for x in g) and g not in B:
                B.append(g)
    # always include the empty monomial if it is useful
    if (0,) * m not in B:
        B.append((0,) * m)
    return sorted(B)


def gram_lp(P, m, verbose=False):
    B = basis_from_support(P, m)
    n = len(B)
    if n > 260:
        return {"feasible": None, "reason": "basis too large", "n": n}
    pairs = list(combinations(range(n), 2))
    # variables: [G_ii (n)], [G_ij (|pairs|)], [t_ij >= |G_ij| (|pairs|)]
    nv = n + 2 * len(pairs)
    off = {p: n + k for k, p in enumerate(pairs)}
    toff = {p: n + len(pairs) + k for k, p in enumerate(pairs)}
    # equality constraints: coefficients of P
    exps = {}
    for i, g in enumerate(B):
        k = tuple(2 * x for x in g)
        exps.setdefault(k, []).append(("d", i))
    for (i, j) in pairs:
        k = tuple(B[i][s] + B[j][s] for s in range(m))
        exps.setdefault(k, []).append(("o", (i, j)))
    Aeq, beq = [], []
    for alpha, terms in exps.items():
        row = np.zeros(nv)
        for kind, val in terms:
            if kind == "d":
                row[val] += 1
            else:
                row[off[val]] += 2
        Aeq.append(row)
        beq.append(P.get(alpha, 0))
    # inequalities: G_ii - sum t >= 0; t >= G_ij; t >= -G_ij
    Aub, bub = [], []
    for i in range(n):
        row = np.zeros(nv)
        row[i] = -1
        for (a, b) in pairs:
            if a == i or b == i:
                row[toff[(a, b)]] += 1
        Aub.append(row)
        bub.append(0)
    for (a, b) in pairs:
        r = np.zeros(nv)
        r[off[(a, b)]] = 1
        r[toff[(a, b)]] = -1
        Aub.append(r)
        bub.append(0)
        r = np.zeros(nv)
        r[off[(a, b)]] = -1
        r[toff[(a, b)]] = -1
        Aub.append(r)
        bub.append(0)
    c = np.zeros(nv)
    for p in pairs:
        c[toff[p]] = 1.0
    # coefficient constraints are INEQUALITIES: (v^T G v)_alpha <= c_alpha,
    # because the leftover P - v^T G v is a sum of monomials with nonnegative
    # coefficients, i.e. monomial times 1^2 (Wagner form).
    Aub = np.array(Aub + list(Aeq), dtype=float)
    bub = np.array(list(bub) + list(beq), dtype=float)
    res = linprog(c, A_ub=Aub, b_ub=bub,
                  bounds=[(None, None)] * (n + len(pairs)) + [(0, None)] * len(pairs),
                  method="highs")
    if not res.success:
        return {"feasible": False, "reason": res.message, "n": n,
                "npairs": len(pairs)}
    x = res.x
    # rationalise all G entries on a common denominator, then verify exactly
    for D in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        def gval(i, j):
            if i == j:
                return Fraction(int(round(x[i] * D)), D)
            key = (i, j) if i < j else (j, i)
            return Fraction(int(round(x[off[key]] * D)), D)

        G = [[gval(i, j) for j in range(n)] for i in range(n)]
        # exact coefficient check
        ok = True
        leftover = {}
        for alpha, terms in exps.items():
            val = Fraction(0)
            for kind, v in terms:
                if kind == "d":
                    val += G[v][v]
                else:
                    val += 2 * G[v[0]][v[1]]
            rem = Fraction(P.get(alpha, 0)) - val
            if rem < 0:
                ok = False
                break
            leftover[alpha] = rem
        if not ok:
            continue
        # Gershgorin / diagonal dominance
        dd = all(G[i][i] >= sum(abs(G[i][j]) for j in range(n) if j != i)
                 for i in range(n))
        if not dd:
            continue
        # LDL^T (rational) -> explicit sum of squares
        sq = []
        L = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        d = [Fraction(0) for _ in range(n)]
        for i in range(n):
            L[i][i] = 1
            d[i] = G[i][i] - sum(d[k] * L[i][k] ** 2 for k in range(i))
            if d[i] < 0:
                break
            for j in range(i + 1, n):
                L[j][i] = (G[j][i] - sum(d[k] * L[j][k] * L[i][k]
                                         for k in range(i))) / d[i] if d[i] else 0
        else:
            for i in range(n):
                if d[i] > 0:
                    coef = [L[j][i] for j in range(n)]
                    sq.append((str(d[i]), [str(v) for v in coef]))
            return {"feasible": True, "n": n, "npairs": len(pairs), "den": D,
                    "diagonally_dominant": dd, "nsquares": len(sq),
                    "leftover_positive_terms": sum(1 for v in leftover.values() if v > 0),
                    "min_leftover": str(min(leftover.values())),
                    "ldl_d": [str(v) for v in d],
                    "basis": [list(g) for g in B],
                    "G": [[str(G[i][j]) for j in range(n)] for i in range(n)],
                    "squares": sq}
    return {"feasible": False, "reason": "rationalisation/verification failed",
            "n": n, "npairs": len(pairs)}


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
        r = gram_lp(P, m - 2)
        out[name] = {"m": m, "pair": [e, f], "P": stats(P), "gram": r}
        print(name, "feasible=", r.get("feasible"), "n=", r.get("n"),
              "reason=", r.get("reason", ""), flush=True)
    p = os.path.join(HERE, "r2290_gram_lp.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
