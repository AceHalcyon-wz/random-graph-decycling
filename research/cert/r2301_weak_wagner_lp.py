# -*- coding: utf-8 -*-
"""R2301c: WEAK Wagner SOS (real-coefficient grouped squares) via an exact LP.

The R2300-A(vii) obstruction only rules out +-1 signs in Wagner's ORIGINAL
form.  Kahn k=2 needs only Delta >= 0, and a sufficient certificate is

   Delta = sum_S y_S ( sum_{A in A(S)} q_{S,A} y_{A-S} )^2 + R,
   R coefficientwise nonnegative,  q real.

Equivalently, for each S let G_S be a PSD Gram matrix on the basis
{y_{A-S}}.  A feasible rational/PSD G gives an explicit W-SOS certificate.
This LP enforces PSD by diagonal dominance (Gershgorin), which is LINEAR:
   G_ii >= sum_{j != i} |G_ij|  (with auxiliary t_ij >= |G_ij|).
All coefficient constraints are linear inequalities (the leftover R is a sum
of monomials times 1^2).  A feasible solution is verified EXACTLY with
Fractions: diagonal dominance (=> PSD) plus coefficient identities.

Test instance: Q3 disjoint pair (e,f)=(0,5), the R2300-A(vii) obstruction pair.

Output: research/cert/r2301_weak_wagner_lp.json
"""
import json
import os
from collections import defaultdict
from fractions import Fraction
from itertools import combinations

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from r2290_wagner_newton import forest_masks
from r2290_square_cert import named
from r2300_wagner_gate import delta_on_H
from r2300_wagner_basis import wagner_groups
from r2300_q3_single import build

HERE = os.path.dirname(os.path.abspath(__file__))


def build_lp(D):
    m = D["m"]
    spins = D["spins"]           # (S, gamma)
    target = {a: c for a, c in D["target"].items() if c}
    per_S = D["per_S"]
    # variable layout: diag[i] (i=0..N-1), gram[p] (p=0..P-1), t[p]
    pairs = []
    pair_index = {}
    by_spin = defaultdict(list)
    for S, ids in per_S.items():
        for i, j in combinations(ids, 2):
            p = len(pairs)
            pairs.append((i, j))
            by_spin[i].append(p)
            by_spin[j].append(p)
            alpha = tuple(S[k] + spins[i][1][k] + spins[j][1][k]
                          for k in range(m))
            pair_index[p] = alpha
    N, P = len(spins), len(pairs)
    nvar = N + 2 * P
    # coefficient rows:  sum diag + 2*sum gram <= Delta_alpha
    d_index = {}
    for i, (S, gamma) in enumerate(spins):
        d = tuple(S[k] + 2 * gamma[k] for k in range(m))
        d_index[i] = d
    alphas = set(target) | set(d_index.values()) | set(pair_index.values())
    rows, rhs = [], []
    # sparse A construction
    rr, cc, vv = [], [], []
    rowi = 0
    for alpha in sorted(alphas):
        cols = defaultdict(float)
        for i, d in d_index.items():
            if d == alpha:
                cols[i] += 1.0
        for p, (i, j) in enumerate(pairs):
            if pair_index[p] == alpha:
                cols[N + p] += 2.0
        for c, v in cols.items():
            rr.append(rowi)
            cc.append(c)
            vv.append(v)
        rhs.append(target.get(alpha, 0))
        rowi += 1
    ncoef = rowi
    # diagonal dominance:  -diag[i] + sum_{p in by_spin[i]} t[p] <= 0
    for i in range(N):
        rr.append(rowi); cc.append(i); vv.append(-1.0)
        for p in by_spin.get(i, []):
            rr.append(rowi); cc.append(N + P + p); vv.append(1.0)
        rhs.append(0)
        rowi += 1
    # t >= gram and t >= -gram
    for p in range(P):
        rr.append(rowi); cc.append(N + p); vv.append(1.0)
        rr.append(rowi); cc.append(N + P + p); vv.append(-1.0)
        rhs.append(0); rowi += 1
        rr.append(rowi); cc.append(N + p); vv.append(-1.0)
        rr.append(rowi); cc.append(N + P + p); vv.append(-1.0)
        rhs.append(0); rowi += 1
    A = coo_matrix((vv, (rr, cc)), shape=(rowi, nvar)).tocsr()
    b = np.array(rhs, dtype=float)
    c = np.zeros(nvar)
    for p in range(P):
        c[N + P + p] = 1.0
    bounds = [(0, None)] * N + [(None, None)] * P + [(0, None)] * P
    res = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method="highs")
    return {"res": res, "N": N, "P": P, "pairs": pairs, "by_spin": by_spin,
            "d_index": d_index, "pair_index": pair_index, "ncoef": ncoef,
            "nconstraints": rowi}


def verify(D, LP, dens=2000):
    if not LP["res"].success:
        return {"lp_success": False, "reason": LP["res"].message}
    x = LP["res"].x
    N, P = LP["N"], LP["P"]
    pairs = LP["pairs"]
    for D0 in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, dens):
        g = [Fraction(int(round(x[i] * D0)), D0) for i in range(N)]
        h = [Fraction(int(round(x[N + p] * D0)), D0) for p in range(P)]
        # exact diagonal dominance
        ok = True
        for i in range(N):
            s = sum(abs(h[p]) for p in LP["by_spin"].get(i, []))
            if g[i] < s:
                ok = False
                break
        if not ok:
            continue
        # exact coefficients
        coeff = defaultdict(Fraction)
        for i, d in LP["d_index"].items():
            coeff[d] += g[i]
        for p, (i, j) in enumerate(pairs):
            coeff[LP["pair_index"][p]] += 2 * h[p]
        rem = {a: Fraction(D["target"].get(a, 0)) - coeff.get(a, 0)
               for a in set(D["target"]) | set(coeff)}
        if all(v >= 0 for v in rem.values()):
            return {"lp_success": True, "den": D0,
                    "diagonally_dominant_psd": True,
                    "remainder_terms": sum(1 for v in rem.values() if v > 0),
                    "remainder_min": str(min(rem.values())),
                    "certificate": "Delta = sum_S y_S v_S^T G_S v_S + R, "
                                   "G_S PSD by diagonal dominance, R coeff>=0"}
    return {"lp_success": True, "rationalisation_failed": True}


def main():
    E = named()["Q3"]
    m = len(E)
    nv = max(max(x) for x in E) + 1
    e_idx, f_idx = 0, 5
    e, f = E[e_idx], E[f_idx]
    H = [E[k] for k in range(m) if k not in (e_idx, f_idx)]
    masks = forest_masks(E, nv)
    Delta, mm = delta_on_H(E, nv, masks, e_idx, f_idx)
    G, _ = wagner_groups(H, nv, e, f)
    D = build("Q3", E, nv, e_idx, f_idx, H, Delta, G)
    LP = build_lp(D)
    v = verify(D, LP)
    out = {"name": "Q3", "e": e_idx, "f": f_idx,
           "Delta_terms": len(Delta),
           "Delta_negative_terms": sum(1 for c in Delta.values() if c < 0),
           "S_groups": len(G), "N_gram_diag": LP["N"],
           "P_gram_offdiag": LP["P"], "constraints": LP["nconstraints"],
           "lp_status": LP["res"].message,
           "verification": v}
    print(json.dumps(out, ensure_ascii=False, indent=1), flush=True)
    p = os.path.join(HERE, "r2301_weak_wagner_lp.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
