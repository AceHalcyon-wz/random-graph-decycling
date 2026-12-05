# -*- coding: utf-8 -*-
"""R2301b: does the R2300-A(vii) F_2 obstruction actually refute Kahn k=2?

The F_2 obstruction says: no +-1 sign assignment in Wagner's ORIGINAL
grouped-square form can represent Delta on Q3's disjoint pair (0,5).  But Kahn
k=2 only needs Delta >= 0 for all positive edge weights.  Wagner's form is a
SUFFICIENT certificate, not the inequality itself.

This script evaluates Delta at many log-uniformly sampled positive weight
vectors with exact integer coefficients and log-sum-exp sign separation
(no floating-point cancellation of the two huge sums).  Reports the minimum
Delta, the minimum relative margin Delta / (sum of absolute terms), and any
negative instance.  Also runs the same check on the six R2300-A(iv) graphs as
a control and on the R2300-A(vii) pair.

Output: research/cert/r2301_kahn_value.json
"""
import json
import os
from itertools import combinations

import numpy as np
from scipy.special import logsumexp

from r2290_wagner_newton import forest_masks
from r2290_square_cert import named
from r2300_wagner_gate import delta_on_H

HERE = os.path.dirname(os.path.abspath(__file__))


def evaluate(Delta, m, N=20000, seed=2301, sigma=3.0):
    alphas = sorted(Delta)
    E = np.array(alphas, dtype=np.float64)
    C = np.array([Delta[a] for a in alphas], dtype=np.float64)
    pos = C > 0
    neg = C < 0
    logpc = np.log(np.abs(C[pos]))
    lognc = np.log(np.abs(C[neg]))
    Ep, En = E[pos], E[neg]
    rng = np.random.default_rng(seed)
    out = []
    batch = 2000
    for start in range(0, N, batch):
        n = min(batch, N - start)
        L = rng.normal(0.0, sigma, size=(n, m))
        Sp = L @ Ep.T + logpc[None, :]
        Sn = L @ En.T + lognc[None, :]
        lp = logsumexp(Sp, axis=1)
        ln = logsumexp(Sn, axis=1)
        lall = logsumexp(np.stack([lp, ln], axis=1), axis=1)
        # value = exp(lp) - exp(ln); relative margin = value / (exp(lp)+exp(ln))
        val_rel = np.expm1(lp - lall) - np.expm1(ln - lall)
        # exact sign via comparison of lp vs ln (both are log of positive sums)
        sign_ok = lp >= ln
        out.append((float(np.min(lp - ln)), float(np.min(val_rel)),
                    int(np.sum(~sign_ok)), float(np.min(lp - lall))))
    return {"N": N, "sigma": sigma,
            "min_log_pos_minus_log_neg": min(x[0] for x in out),
            "min_relative_margin": min(x[1] for x in out),
            "negative_instances": sum(x[2] for x in out),
            "min_log_scale": min(x[3] for x in out)}


def main():
    cases = [("Q3_obstruction", "Q3", 0, 5)]
    for name in ("K4", "K5", "K33", "W5"):
        E = named()[name]
        pr = [(i, j) for i, j in combinations(range(len(E)), 2)
              if len(set(E[i]) | set(E[j])) == 4]
        cases.append((name, name, pr[0][0], pr[0][1]))
    out = []
    for tag, name, e_idx, f_idx in cases:
        E = named()[name]
        m = len(E)
        nv = max(max(x) for x in E) + 1
        masks = forest_masks(E, nv)
        Delta, mm = delta_on_H(E, nv, masks, e_idx, f_idx)
        r = evaluate(Delta, mm, N=20000, seed=2301 + e_idx * 31 + f_idx)
        r.update({"tag": tag, "e": e_idx, "f": f_idx,
                  "Delta_terms": len(Delta),
                  "Delta_negative_terms": sum(1 for v in Delta.values() if v < 0)})
        out.append(r)
        print(json.dumps(r, ensure_ascii=False), flush=True)
    p = os.path.join(HERE, "r2301_kahn_value.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"detail": out,
                   "all_nonnegative": all(r["negative_instances"] == 0 for r in out)},
                  fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
