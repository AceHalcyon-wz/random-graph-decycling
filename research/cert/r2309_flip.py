# -*- coding: utf-8 -*-
"""R2309: flip-component decomposition of the minimum-transversal family.

R2308-A showed tau = |supp - core| (flexible vertices) is LINEAR in n on the
finite-n gate, so N_K <= 2^tau is useless and tau = o(n) is not a viable (L)
route.  The observed N_K stays small while tau grows, so the optima must be
strongly correlated: they should FACTORIZE over independent "flip components".

Define, on the flexible vertex set F = supp - core:
  (G1) single-swap graph: v ~ w iff B xor B' = {v,w} for two min transversals;
  (G2) co-occurrence graph: v ~ w iff v,w in B xor B' for some pair.
Let chi_1, chi_2 be the numbers of connected components of G1, G2 restricted
to F.  Test (a) N_K <= 2^chi_i, (b) the exact factorization
    N_K = prod_i n_i,  n_i = # of distinct traces B cap C_i on component C_i,
which holds for minimum vertex covers of bipartite graphs (Dulmage-Mendelsohn)
but is a CONJECTURE for our bicycle clutter.

Output: research/cert/r2309_flip.json
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from r2307_delta_h import er_graph, build, all_min_decycling, bits  # noqa: E402


def components(nodes, edges):
    parent = {v: v for v in nodes}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    comps = {}
    for v in nodes:
        comps.setdefault(find(v), set()).add(v)
    return list(comps.values())


def one(n, c, seed):
    E = er_graph(n, c, 2309000 + 1000 * n + 100 * c + seed)
    adj = build(n, E)
    s, sols, nodes, memo = all_min_decycling(adj, n)
    L = list(sols)
    NK = len(L)
    full = (1 << n) - 1
    core, supp = full, 0
    for B in L:
        core &= B
        supp |= B
    flex = supp & ~core
    F = list(bits(flex))
    e1, e2 = [], []
    for i in range(NK):
        for j in range(i + 1, NK):
            D = L[i] ^ L[j]
            dl = list(bits(D))
            if len(dl) == 2:
                e1.append((dl[0], dl[1]))
            for a in range(len(dl)):
                for b in range(a + 1, len(dl)):
                    e2.append((dl[a], dl[b]))
    c1 = components(F, e1) if F else []
    c2 = components(F, e2) if F else []
    chi1, chi2 = len(c1), len(c2)

    def factor(comps):
        prod = 1
        for C in comps:
            mask = 0
            for v in C:
                mask |= 1 << v
            traces = {B & mask for B in L}
            prod *= len(traces)
        return prod

    f1, f2 = factor(c1), factor(c2)
    return {"n": n, "c": c, "seed": seed, "E0": s, "NK": NK,
            "tau": len(F), "chi1": chi1, "chi2": chi2,
            "NK_le_2chi1": NK <= 2 ** chi1,
            "NK_le_2chi2": NK <= 2 ** chi2,
            "factor1": f1, "factor2": f2,
            "factorization1": f1 == NK, "factorization2": f2 == NK,
            "chi2_over_n": chi2 / n, "nodes": nodes}


def main():
    rows = []
    for n in (12, 14, 16, 18, 20, 22, 24):
        for c in (3, 4):
            for seed in range(5):
                rows.append(one(n, c, seed))
        print("n", n, "done", flush=True)
    by = {}
    for n in (12, 14, 16, 18, 20, 22, 24):
        sub = [r for r in rows if r["n"] == n]
        by[str(n)] = {"seeds": len(sub),
                      "mean_NK": round(float(np.mean([r["NK"] for r in sub])), 2),
                      "mean_tau": round(float(np.mean([r["tau"] for r in sub])), 2),
                      "mean_chi1": round(float(np.mean([r["chi1"] for r in sub])), 2),
                      "mean_chi2": round(float(np.mean([r["chi2"] for r in sub])), 2),
                      "mean_chi2_over_n": round(float(np.mean(
                          [r["chi2_over_n"] for r in sub])), 4),
                      "factorization2_all": all(r["factorization2"] for r in sub),
                      "factorization1_all": all(r["factorization1"] for r in sub)}
        print(by[str(n)], flush=True)
    ns = np.array([float(n) for n in (12, 14, 16, 18, 20, 22, 24)])
    rc = np.array([by[str(int(n))]["mean_chi2_over_n"] for n in ns])
    summary = {"cases": len(rows),
               "NK_le_2chi1_all": all(r["NK_le_2chi1"] for r in rows),
               "NK_le_2chi2_all": all(r["NK_le_2chi2"] for r in rows),
               "factorization1_all": all(r["factorization1"] for r in rows),
               "factorization2_all": all(r["factorization2"] for r in rows),
               "trend_chi2_over_n_slope": round(float(np.polyfit(ns, rc, 1)[0]), 6),
               "by_n": by}
    p = os.path.join(HERE, "r2309_flip.json")
    json.dump({"summary": summary, "detail": rows},
              open(p, "w", encoding="utf-8"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "by_n"},
                     indent=1), flush=True)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
