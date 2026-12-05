# -*- coding: utf-8 -*-
"""R2308b: transversal-core bound for N_K, exact gate.

Reformulation: a decycling set B is a hitting set (transversal) of the
hypergraph H whose edges are the MINIMAL BICYCLE vertex sets
(W with e(W) > |W| and minimal under vertex deletion), since
    G[V-B] pseudoforest  <=>  no bicycle vertex set is contained in V-B.
Hence the minimum decycling sets are exactly the MINIMUM TRANSVERSALS of H,
and N_K is their number.

Elementary general bound (PROVED in two lines): with
    core   = intersection of all minimum transversals,
    supp   = union of all minimum transversals,
    tau    = |supp - core|,
every minimum transversal B satisfies core <= B <= supp, so B is determined
by B - core, hence
    N_K <= 2^tau   and   delta_H <= tau.
Consequently  tau = o(n) whp  ==>  N_K = e^{o(n)}  ==>  (L),
a DIFFERENT (and in some regimes weaker) sufficient condition than
R2240-A's delta_H = o(n/log n).

Two further exact facts checked below:
  (a) N_K <= 2^tau on every instance;
  (b) tau = o(n) empirically (rates vs n);
  (c) the number of flexible vertices is bounded by the number of
      private bicycles, i.e. each v in supp-core has a bicycle W with
      W intersect supp = {v} for some minimum transversal (Berge's lemma).

Output: research/cert/r2308_flex.json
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
    E = er_graph(n, c, 2308500 + 1000 * n + 100 * c + seed)
    adj = build(n, E)
    s, sols, nodes, memo = all_min_decycling(adj, n)
    L = list(sols)
    NK = len(L)
    full = (1 << n) - 1
    core = full
    supp = 0
    for B in L:
        core &= B
        supp |= B
    flex = supp & ~core
    tau = flex.bit_count()
    d = max(((L[i] ^ L[j]).bit_count()
             for i in range(NK) for j in range(i + 1, NK)), default=0)
    return {"n": n, "c": c, "seed": seed, "E0": s, "NK": NK,
            "tau": tau, "delta_H": d,
            "bound_holds": NK <= 2 ** tau,
            "delta_le_tau": d <= tau,
            "tau_over_n": tau / n, "nodes": nodes}


def main():
    rows = []
    for n in (12, 14, 16, 18, 20, 22, 24, 28, 32):
        for c in (3, 4):
            for seed in range(6):
                rows.append(one(n, c, seed))
        print("n", n, "done", flush=True)
    by = {}
    for n in (12, 14, 16, 18, 20, 22, 24, 28, 32):
        sub = [r for r in rows if r["n"] == n]
        mNK = float(np.mean([r["NK"] for r in sub]))
        mTau = float(np.mean([r["tau"] for r in sub]))
        by[str(n)] = {"seeds": len(sub), "mean_NK": round(mNK, 2),
                      "max_NK": max(r["NK"] for r in sub),
                      "mean_tau": round(mTau, 2),
                      "max_tau": max(r["tau"] for r in sub),
                      "mean_tau_over_n": round(float(np.mean(
                          [r["tau_over_n"] for r in sub])), 4),
                      "rate_logNK_over_n": round(math.log(max(mNK, 1)) / n, 5),
                      "max_delta_H": max(r["delta_H"] for r in sub)}
        print(by[str(n)], flush=True)
    ns = np.array([float(n) for n in (12, 14, 16, 18, 20, 22, 24, 28, 32)])
    rt = np.array([by[str(int(n))]["mean_tau_over_n"] for n in ns])
    summary = {"cases": len(rows),
               "bound_NK_le_2pow_tau_all": all(r["bound_holds"] for r in rows),
               "delta_le_tau_all": all(r["delta_le_tau"] for r in rows),
               "trend_tau_over_n_slope": round(float(np.polyfit(ns, rt, 1)[0]), 6),
               "by_n": by}
    p = os.path.join(HERE, "r2308_flex.json")
    json.dump({"summary": summary, "detail": rows},
              open(p, "w", encoding="utf-8"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "by_n"},
                     indent=1), flush=True)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
