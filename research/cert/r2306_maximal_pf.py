# -*- coding: utf-8 -*-
"""R2306: maximal pseudoforests; exact gate and the R2173-A(iii) first-moment no-go.

Family A = { A subset V : G[A] is a pseudoforest (every component <= 1 cycle) }
is HEREDITARY (closed under vertex deletion).  Hence for A in A:

    A globally maximal (no R != empty with A+R in A)
        <=>  no single v outside A has A+v in A   (g(A)=0).

Proof of <=: if A+R in A and v in R then A+v subset A+R, and A is hereditary.
Moreover the maximum-size layer satisfies  {A in A_K : maximal} = A_K, so
N_K^** = N_K EXACTLY (R2173-A(iii)'s object at the top layer).

R2173-A(iii) gives the Kahn-free sufficient condition
    sum_k E[N_k^**] = e^{o(n)}   ==>   (L).
This script computes N_k and N_k^** = #{A in A_k : g(A)=0} exactly for ER graphs,
verifies the two identities above, and measures whether the first moment is
exponential (which would KILL the sufficient condition as an ER route).

Addability test (R2147-A(i)): for v outside A, with d = deg_A(v) and t_S(v) the
number of TREE components of G[A] touched by v, A+v is a pseudoforest iff
d - t_S <= 1.  We compute both with an exact DSU per subset.

Output: research/cert/r2306_maximal_pf.json
"""
import json
import math
import os
import sys
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def er_graph(n, c, seed):
    rng = np.random.default_rng(seed)
    return [(i, j) for i in range(n) for j in range(i + 1, n)
            if rng.random() < c / n]


def exact_layers(n, edges):
    """returns N[k], M[k] (maximal), and the number of addable vertices summed."""
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    E = list(edges)
    N = [0] * (n + 1)
    M = [0] * (n + 1)
    Sg = [0] * (n + 1)
    par = [0] * n
    cyc = [0] * n

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for mask in range(1 << n):
        for i in range(n):
            par[i] = i
            cyc[i] = 0
        ok = True
        for u, v in E:
            if not ((mask >> u) & 1 and (mask >> v) & 1):
                continue
            a, b = find(u), find(v)
            if a == b:
                cyc[a] += 1
                if cyc[a] > 1:
                    ok = False
                    break
            else:
                par[a] = b
                cyc[b] += cyc[a]
                if cyc[b] > 1:
                    ok = False
                    break
        if not ok:
            continue
        k = mask.bit_count()
        N[k] += 1
        # root cycle counts, and addability of each outside vertex
        roots = {}
        for u in range(n):
            if (mask >> u) & 1:
                r = find(u)
                roots[r] = cyc[r]
        g = 0
        for v in range(n):
            if (mask >> v) & 1:
                continue
            nb = adj[v] & mask
            d = nb.bit_count()
            if d <= 1:
                g += 1
                continue
            touched = set()
            x = nb
            while x:
                low = x & -x
                u = low.bit_length() - 1
                touched.add(find(u))
                x ^= low
            tS = sum(1 for r in touched if roots.get(r, 0) == 0)
            if d - tS <= 1:
                g += 1
        Sg[k] += g
        if g == 0:
            M[k] += 1
    return N, M, Sg


def one(name, n, edges):
    N, M, Sg = exact_layers(n, edges)
    K = max(k for k in range(n + 1) if N[k])
    ident = all((k + 1) * N[k + 1] == Sg[k] for k in range(n))
    return {"name": name, "n": n, "m": len(edges), "K": K,
            "N_K": N[K], "M_K": M[K], "top_layer_all_maximal": M[K] == N[K],
            "sum_N": sum(N), "sum_M": sum(M),
            "log_sum_M_over_n": math.log(max(sum(M), 1)) / n,
            "log_N_K_over_n": math.log(max(N[K], 1)) / n,
            "extension_identity": ident,
            "N": N, "M": M}


def main():
    out = []
    for n in (10, 12, 14, 16, 18):
        for c in (3, 6):
            for seed in (1, 2, 3):
                E = er_graph(n, c, 1000 * n + 10 * c + seed)
                r = one(f"ER_n{n}_c{c}_s{seed}", n, E)
                out.append(r)
                print(r["name"], "K", r["K"], "N_K", r["N_K"],
                      "sumM", r["sum_M"], "rate", round(r["log_sum_M_over_n"], 4),
                      flush=True)
    # a few small n where the first-moment exponent can be averaged over many seeds
    for n in (10, 12, 14):
        vals = []
        for seed in range(30):
            E = er_graph(n, 3, 7000 + seed)
            r = one(f"ERavg_n{n}_s{seed}", n, E)
            vals.append(r["sum_M"])
            out.append(r)
        print("avg n", n, "mean sumM", sum(vals) / len(vals),
              "rate", math.log(sum(vals) / len(vals)) / n, flush=True)
    summary = {
        "cases": len(out),
        "top_layer_all_maximal_all": all(r["top_layer_all_maximal"] for r in out),
        "extension_identity_all": all(r["extension_identity"] for r in out),
        "rate_sumM_by_n": {str(n): [round(r["log_sum_M_over_n"], 5)
                                    for r in out if r["n"] == n and
                                    r["name"].startswith("ER_n") and "_c3_" in r["name"]]
                           for n in (10, 12, 14, 16, 18)},
        "M_over_N_by_n": {str(n): round(
            sum(r["sum_M"] for r in out if r["n"] == n and r["name"].startswith("ER_n")) /
            max(1, sum(r["sum_N"] for r in out if r["n"] == n and r["name"].startswith("ER_n"))), 5)
            for n in (10, 12, 14, 16, 18)},
    }
    p = os.path.join(HERE, "r2306_maximal_pf.json")
    json.dump({"summary": summary, "detail": out}, open(p, "w", encoding="utf-8"),
              indent=1)
    print(json.dumps(summary, indent=1), flush=True)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
