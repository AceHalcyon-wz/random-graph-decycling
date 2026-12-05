"""R2290k: joint Gram LP over ALL monomial-multiplier parity blocks.

Wagner form:  N = sum_delta w^delta (sum_gamma q_{delta,gamma} w^gamma)^2
              + (remainder with no negative coefficient),
delta in {0,1}^m, gamma in {0,1}^m.  For each delta take the basis
B_delta = {gamma : 2 gamma + delta in supp(N)} and a symmetric Gram matrix
G^delta.  PSD is certified by diagonal dominance (Gershgorin):
    G_ii >= sum_{j != i} |G_ij|,
which is LINEAR after introducing t_ij >= |G_ij|.  All coefficient constraints
are inequalities (the leftover is a sum of monomials times 1^2).  The LP is
rationalised and re-verified exactly with Fractions; LDL^T then produces an
explicit rational sum of squares, i.e. a genuine Wagner certificate.

Output: research/cert/r2290_block_gram.json
"""
import json
import os
from fractions import Fraction
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog

from r2290_square_cert import class_gfs, certificate, named, stats

HERE = os.path.dirname(os.path.abspath(__file__))


def parity(alpha):
    return tuple(x % 2 for x in alpha)


def blocks(N, m, max_blocks=12, max_basis=36):
    supp = set(N.keys())
    D = {(0,) * m}
    for alpha, c in N.items():
        if c < 0:
            D.add(parity(alpha))
    D = sorted(D)[:max_blocks]
    out = []
    for delta in D:
        B = []
        for gamma in product((0, 1), repeat=m):
            key = tuple(2 * gamma[i] + delta[i] for i in range(m))
            if key in supp:
                B.append(gamma)
                if len(B) >= max_basis:
                    break
        if B:
            out.append((delta, sorted(B)))
    return out


def block_lp(N, m, max_blocks=12, max_basis=36):
    bl = blocks(N, m, max_blocks, max_basis)
    if not bl:
        return {"feasible": False, "reason": "no blocks"}
    # variable layout
    idx = {}
    k = 0
    for bi, (delta, B) in enumerate(bl):
        for i in range(len(B)):
            idx[(bi, i, i)] = k
            k += 1
        for i, j in combinations(range(len(B)), 2):
            idx[(bi, i, j)] = k
            k += 1
    off_start = k
    for bi, (delta, B) in enumerate(bl):
        for i, j in combinations(range(len(B)), 2):
            idx[("t", bi, i, j)] = k
            k += 1
    nv = k
    # coefficient constraints
    coef_rows = {}
    for bi, (delta, B) in enumerate(bl):
        for i, g in enumerate(B):
            key = tuple(2 * g[s] + delta[s] for s in range(m))
            coef_rows.setdefault(key, []).append((1, idx[(bi, i, i)]))
        for i, j in combinations(range(len(B)), 2):
            key = tuple(B[i][s] + B[j][s] + delta[s] for s in range(m))
            coef_rows.setdefault(key, []).append((2, idx[(bi, i, j)]))
    Aub, bub = [], []
    allkeys = sorted(set(N) | set(coef_rows))
    for alpha in allkeys:
        row = np.zeros(nv)
        for w, v in coef_rows.get(alpha, ()):
            row[v] += w
        Aub.append(row)
        bub.append(N.get(alpha, 0))
    # diagonal dominance per block
    for bi, (delta, B) in enumerate(bl):
        nB = len(B)
        for i in range(nB):
            row = np.zeros(nv)
            row[idx[(bi, i, i)]] = -1
            for a, b in combinations(range(nB), 2):
                if a == i or b == i:
                    row[idx[("t", bi, a, b)]] += 1
            Aub.append(row)
            bub.append(0)
        for a, b in combinations(range(nB), 2):
            r = np.zeros(nv)
            r[idx[(bi, a, b)]] = 1
            r[idx[("t", bi, a, b)]] = -1
            Aub.append(r)
            bub.append(0)
            r = np.zeros(nv)
            r[idx[(bi, a, b)]] = -1
            r[idx[("t", bi, a, b)]] = -1
            Aub.append(r)
            bub.append(0)
    c = np.zeros(nv)
    for key, v in idx.items():
        if isinstance(key[0], str):
            c[v] = 1.0
    res = linprog(c, A_ub=np.array(Aub), b_ub=np.array(bub),
                  bounds=[(None, None)] * off_start + [(0, None)] * (nv - off_start),
                  method="highs")
    if not res.success:
        return {"feasible": False, "reason": res.message, "nvar": nv,
                "nblocks": len(bl), "basis_sizes": [len(B) for _, B in bl],
                "nconst": len(Aub)}
    x = res.x
    for D in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        G = {}
        for key, v in idx.items():
            if isinstance(key[0], str):
                continue
            G[key] = Fraction(int(round(x[v] * D)), D)
        # exact coefficient check
        rem = {}
        ok = True
        for alpha in allkeys:
            val = Fraction(0)
            for w, v in coef_rows.get(alpha, ()):
                # find (bi,i,j) key from variable index
                val += w * next((G[k] for k in G if idx[k] == v), 0)
            r = Fraction(N.get(alpha, 0)) - val
            if r < 0:
                ok = False
                break
            rem[alpha] = r
        if not ok:
            continue
        # exact diagonal dominance
        dd = True
        for bi, (delta, B) in enumerate(bl):
            nB = len(B)
            for i in range(nB):
                s = sum(abs(G[(bi, min(i, j), max(i, j))]) for j in range(nB) if j != i)
                if G[(bi, i, i)] < s:
                    dd = False
        if not dd:
            continue
        # LDL^T for each block
        squares = []
        for bi, (delta, B) in enumerate(bl):
            nB = len(B)
            M = [[G[(bi, min(i, j), max(i, j))] for j in range(nB)] for i in range(nB)]
            L = [[Fraction(0)] * nB for _ in range(nB)]
            d = [Fraction(0)] * nB
            for i in range(nB):
                L[i][i] = 1
                d[i] = M[i][i] - sum(d[k] * L[i][k] ** 2 for k in range(i))
                if d[i] < 0:
                    break
                for j in range(i + 1, nB):
                    L[j][i] = ((M[j][i] - sum(d[k] * L[j][k] * L[i][k]
                                              for k in range(i))) / d[i]
                               if d[i] else 0)
            else:
                for i in range(nB):
                    if d[i] > 0:
                        squares.append({"delta": list(delta),
                                        "d": str(d[i]),
                                        "coef": [str(L[j][i]) for j in range(nB)],
                                        "basis": [list(g) for g in B]})
        return {"feasible": True, "nvar": nv, "nblocks": len(bl),
                "basis_sizes": [len(B) for _, B in bl], "nconst": len(Aub),
                "den": D, "nsquares": len(squares),
                "remainder_terms": sum(1 for v in rem.values() if v > 0),
                "squares": squares[:40]}
    return {"feasible": False, "reason": "rationalisation/verification failed",
            "nvar": nv, "nblocks": len(bl)}


def main():
    out = {}
    for name in ("K4", "K5", "K33", "W5", "prism"):
        E = named()[name]
        m = len(E)
        nv = max(max(e) for e in E) + 1
        pairs = [(i, j) for i, j in combinations(range(m), 2)
                 if len(set(E[i]) | set(E[j])) == 4]
        e, f = pairs[0]
        H = [E[k] for k in range(m) if k not in (e, f)]
        gf = class_gfs(H, nv, (E[e][0], E[e][1], E[f][0], E[f][1]))
        N = certificate(gf, m - 2)["N"]
        r = block_lp(N, m - 2, max_basis=24)
        out[name] = {"N": stats(N), "block_gram": r}
        print(name, "feas=", r.get("feasible"), "nvar=", r.get("nvar"),
              "nblocks=", r.get("nblocks"), "nsq=", r.get("nsquares"),
              "reason=", str(r.get("reason", ""))[:70], flush=True)
    p = os.path.join(HERE, "r2290_block_gram.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
