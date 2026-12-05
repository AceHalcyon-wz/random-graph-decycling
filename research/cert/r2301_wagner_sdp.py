# -*- coding: utf-8 -*-
"""R2301d: decide whether a GENERAL PSD Gram (not diagonally dominant)
gives a weak Wagner SOS certificate on the R2300-A(vii) obstruction pair.

The R2301c LP was infeasible, but diagonal dominance is only SUFFICIENT for
PSD.  Here we parameterise the grouped squares directly by real coefficients
q_{S,A} and minimise the exact polynomial residual

   loss(q) = sum_alpha ( sum_S sum_{A,A'} q_A q_A' [S+g_A+g_A'=alpha]
                          - Delta_alpha )^2

with an analytic gradient and L-BFGS-B from several starts.  A zero residual
means Delta = sum_S y_S (sum_A q_A y_{A-S})^2 + R with R coefficientwise >=0
(if we allow R) -- an explicit W-SOS certificate, which PROVES Kahn k=2 on
this pair and shows the +-1 obstruction is an artefact of the sign
restriction rather than of the inequality.

All polynomial identities are later re-checked in exact integer/rational
arithmetic; the optimisation itself is a heuristic existence probe.

Output: research/cert/r2301_wagner_sdp.json
"""
import json
import os
from collections import defaultdict
from itertools import combinations

import numpy as np
from scipy.optimize import minimize

from r2290_wagner_newton import forest_masks
from r2290_square_cert import named
from r2300_wagner_gate import delta_on_H
from r2300_wagner_basis import wagner_groups
from r2300_q3_single import build

HERE = os.path.dirname(os.path.abspath(__file__))


def prepare(D):
    m = D["m"]
    spins = D["spins"]
    per_S = D["per_S"]
    target = {a: c for a, c in D["target"].items() if c}
    # term list: (exponent, i, j, weight) with i <= j in the same group
    terms = []
    for S, ids in per_S.items():
        for i in ids:
            d = tuple(S[k] + 2 * spins[i][1][k] for k in range(m))
            terms.append((d, i, i, 1.0))
        for i, j in combinations(ids, 2):
            a = tuple(S[k] + spins[i][1][k] + spins[j][1][k]
                      for k in range(m))
            terms.append((a, i, j, 2.0))
    alphas = sorted(set(target) | {t[0] for t in terms})
    aidx = {a: k for k, a in enumerate(alphas)}
    # group terms by alpha for fast evaluation
    by_alpha = defaultdict(list)
    for a, i, j, w in terms:
        by_alpha[a].append((i, j, w))
    # contributions per variable for the gradient
    by_var = defaultdict(list)
    for a, i, j, w in terms:
        by_var[i].append((a, j, w))
        if j != i:
            by_var[j].append((a, i, w))
    b = np.array([target.get(a, 0) for a in alphas], dtype=float)
    return {"alphas": alphas, "aidx": aidx, "by_alpha": by_alpha,
            "by_var": by_var, "b": b, "n": len(D["spins"])}


def loss_grad(q, P):
    coeff = np.zeros(len(P["alphas"]), dtype=float)
    for a, trip in P["by_alpha"].items():
        k = P["aidx"][a]
        s = 0.0
        for i, j, w in trip:
            s += w * q[i] * q[j]
        coeff[k] = s
    r = coeff - P["b"]
    loss = float(r @ r)
    grad = np.zeros_like(q)
    for i, lst in P["by_var"].items():
        g = 0.0
        for a, j, w in lst:
            g += r[P["aidx"][a]] * w * q[j]
        grad[i] = 4.0 * g
    return loss, grad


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
    P = prepare(D)
    scale = float(np.linalg.norm(P["b"]))
    print("vars", P["n"], "alphas", len(P["alphas"]),
          "b_norm", scale, flush=True)
    best = None
    rng = np.random.default_rng(2301)
    for restart in range(6):
        q0 = rng.normal(0, 0.6, size=P["n"]) if restart else np.ones(P["n"])
        res = minimize(loss_grad, q0, args=(P,), jac=True, method="L-BFGS-B",
                      options={"maxiter": 800, "ftol": 1e-14, "gtol": 1e-12})
        rel = res.fun / (scale ** 2)
        print("restart", restart, "loss", res.fun, "rel", rel,
              "nit", res.nit, flush=True)
        if best is None or res.fun < best[0]:
            best = (res.fun, rel, res.x.copy(), res.nit)
        if rel < 1e-12:
            break
    out = {"name": "Q3", "e": e_idx, "f": f_idx,
           "n_terms": len(P["alphas"]), "n_variables": P["n"],
           "b_norm": scale,
           "best_loss": float(best[0]), "best_relative": float(best[1]),
           "best_nit": int(best[2].size), "iterations": int(best[3]),
           "exact_zero_residual": bool(best[1] < 1e-12),
           "q_range": [float(best[2].min()), float(best[2].max())],
           "q_sample": [float(x) for x in best[2][:12]]}
    p = os.path.join(HERE, "r2301_wagner_sdp.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1), flush=True)


if __name__ == "__main__":
    main()
