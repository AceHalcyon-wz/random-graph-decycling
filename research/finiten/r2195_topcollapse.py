"""R2195: growth of the top-layer collapse  R_top = log(N_{K-1}/N_K)
and of  Lambda_{K-1} = log((n-K+1)/(K) * N_{K-1}/N_K) = -log pi_{K-1}.
(U)'s slope half needs max_k Lambda_k <= beta^*, and Lambda is increasing,
so it reduces to the single quantity Lambda_{K-1}.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
from research.finiten.r2200_teprofile import er_edges, profile  # noqa: E402

OUT = os.path.join("decycling_results", "finiten")
os.makedirs(OUT, exist_ok=True)


def one(n, c, seed):
    ed = er_edges(n, c, seed)
    hist, pf, pc, ex = profile(n, ed)
    N = hist.sum(axis=1)
    ks = np.nonzero(N > 0)[0]
    K = int(ks.max())
    if K < 1 or N[K - 1] == 0:
        return None
    R = float(np.log(float(N[K - 1]) / float(N[K])))
    Lam = R + float(np.log((n - K + 1) / K))
    return {"n": n, "c": c, "seed": int(seed), "K": K,
            "NK": int(N[K]), "NKm1": int(N[K - 1]),
            "R_top": R, "Lambda": Lam,
            "lam_over_n": Lam / n, "R_over_n": R / n,
            "log_binom": float(np.log(np.math.comb(n, K))) if hasattr(np, "math") else None}


def main():
    rows = []
    plan = []
    for c in (3, 4):
        for n in (20, 22, 24, 26, 28):
            for s in range(4):
                plan.append((n, c, 880000 + 91 * s + 7 * c + n))
    for (n, c, seed) in plan:
        r = one(n, c, seed)
        if r is None:
            print("skip", n, c, seed, flush=True)
            continue
        rows.append(r)
        print(json.dumps(r, ensure_ascii=False), flush=True)
        with open(os.path.join(OUT, "r2195_topcollapse.json"), "w",
                  encoding="utf-8") as f:
            json.dump(rows, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
