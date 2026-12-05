# -*- coding: utf-8 -*-
"""R2308: annealed rate of the crossing-bicycle triple count.

R2307-A(iii) reduces delta_H = o(n/log n) whp to an upper bound on
    E[ #{(B,B',W)} ],
where B,B' are minimum decycling sets and W a bicycle crossing the
alternating region.  A first moment over the RAW graph is empty (bicycles of
size Theta(n) are exponentially many).  This script measures the actual
finite-n annealed rate of the CONDITIONED triple count, using the exact FPT
engine, to decide whether the conditional-count route is viable.

For every graph we compute
    NK          = number of minimum decycling sets (= N_K),
    pairs       = C(NK,2),
    T           = sum over pairs of |B xor B'| / 2  (= number of (pair, s) atoms;
                  each such atom has >= 1 crossing bicycle by R2307-A(i)),
    rate_NK     = (1/n) log E[NK]  over seeds (log of the sample mean),
    rate_T      = (1/n) log E[T]   over seeds.
Output: research/cert/r2308_triple_rate.json
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from r2307_delta_h import er_graph, build, all_min_decycling  # noqa: E402


def one(n, c, seed):
    E = er_graph(n, c, 2308000 + 1000 * n + 100 * c + seed)
    adj = build(n, E)
    s, sols, nodes, memo = all_min_decycling(adj, n)
    L = list(sols)
    NK = len(L)
    T = 0
    mx = 0
    for i in range(NK):
        for j in range(i + 1, NK):
            x = (L[i] ^ L[j]).bit_count()
            mx = max(mx, x)
            T += x // 2
    return {"n": n, "c": c, "seed": seed, "E0": s, "NK": NK,
            "T": T, "delta_H": mx, "nodes": nodes}


def main():
    rows = []
    for n in (12, 14, 16, 18, 20, 22, 24):
        for c in (3, 4):
            for seed in range(8):
                r = one(n, c, seed)
                rows.append(r)
            print("n", n, "c", c, "done", flush=True)
    by = {}
    for n in (12, 14, 16, 18, 20, 22, 24):
        sub = [r for r in rows if r["n"] == n]
        mNK = float(np.mean([r["NK"] for r in sub]))
        mT = float(np.mean([r["T"] for r in sub]))
        by[str(n)] = {"seeds": len(sub),
                      "mean_NK": round(mNK, 3),
                      "max_NK": max(r["NK"] for r in sub),
                      "mean_T": round(mT, 3),
                      "max_T": max(r["T"] for r in sub),
                      "rate_logNK_over_n": round(math.log(max(mNK, 1)) / n, 5),
                      "rate_logT_over_n": round(math.log(max(mT, 1)) / n, 5),
                      "mean_delta_H": round(float(np.mean(
                          [r["delta_H"] for r in sub])), 3),
                      "max_delta_H": max(r["delta_H"] for r in sub)}
        print(by[str(n)], flush=True)
    # least-squares trend of the two rates vs n
    ns = np.array([float(n) for n in (12, 14, 16, 18, 20, 22, 24)])
    rN = np.array([by[str(int(n))]["rate_logNK_over_n"] for n in ns])
    rT = np.array([by[str(int(n))]["rate_logT_over_n"] for n in ns])
    out = {"by_n": by,
           "trend_rate_NK_slope": round(float(np.polyfit(ns, rN, 1)[0]), 6),
           "trend_rate_T_slope": round(float(np.polyfit(ns, rT, 1)[0]), 6),
           "cases": len(rows),
           "verdict": ("rates decreasing" if np.polyfit(ns, rT, 1)[0] < 0
                       else "rates not decreasing")}
    p = os.path.join(HERE, "r2308_triple_rate.json")
    json.dump({"summary": out, "detail": rows},
              open(p, "w", encoding="utf-8"), indent=1)
    print(json.dumps({"trend_NK": out["trend_rate_NK_slope"],
                      "trend_T": out["trend_rate_T_slope"],
                      "verdict": out["verdict"]}, indent=1), flush=True)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
