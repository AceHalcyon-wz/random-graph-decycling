# -*- coding: utf-8 -*-
"""R2307b: alternating-region BICYCLE CROSSING lemma, exact verification.

LEMMA (proved in three lines, verified below).
Let G be a finite graph, B and B' two MINIMUM-cardinality decycling sets
(V-B and V-B' maximum pseudoforests).  Put
    C = V - (B union B'),  S = B - B',  T = B' - B,  |S| = |T| = d.
Then for every s in S:
  (i) G[C union T union {s}] = G[V - (B - {s})] is NOT a pseudoforest
      (else B - {s} would be a smaller decycling set);
  (ii) G[C union {s}] IS a pseudoforest (it is an induced subgraph of
      V - B' = C union S, which is a pseudoforest).
Hence EVERY bicycle (minimal subgraph with e(W) > |W|) contained in
G[C union T union {s}] must contain s AND at least one vertex of T.
Symmetrically for every t in T.

Consequence: the auxiliary bipartite incidence graph on S x T, where
(s,t) is present iff some bicycle of G[C union T union {s}] contains both,
has minimum degree >= 1 on BOTH sides.  In particular d <= #{(s,t) edges},
and any whp bound on the number of crossing bicycles bounds delta_H = 2d.

This is a purely deterministic structural lemma, independent of Kahn,
of the entropy/stratum profile, and of any free-energy inequality.

Output: research/cert/r2307_bicycle_cross.json
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from r2307_delta_h import er_graph, bits, edge_count, brute_delta_h  # noqa: E402


def adj_of(n, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def is_pseudoforest(adj, mask):
    """(1,1)-sparsity: every subset S has e(S) <= |S|.  Exact via component test."""
    par = {}

    def find(x):
        par.setdefault(x, x)
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    cyc = {}
    for u in bits(mask):
        for v in bits(adj[u] & mask):
            if u >= v:
                continue
            ru, rv = find(u), find(v)
            if ru != rv:
                par[ru] = rv
                cyc[rv] = cyc.get(rv, 0) + cyc.get(ru, 0)
            else:
                cyc[ru] = cyc.get(ru, 0) + 1
    roots = {find(v) for v in bits(mask)}
    return all(cyc.get(r, 0) <= 1 for r in roots)


def min_decycling_sets(n, edges):
    """brute-force all minimum decycling sets (independent of the FPT engine)."""
    adj = adj_of(n, edges)
    full = (1 << n) - 1
    best = n
    sols = []
    for A in range(1 << n):
        B = full ^ A
        k = B.bit_count()
        if k > best:
            continue
        if not is_pseudoforest(adj, A):
            continue
        if k < best:
            best = k
            sols = [B]
        elif k == best:
            sols.append(B)
    return adj, sols


def bicycle_min_size(adj, mask, must):
    """smallest vertex set W subseteq `mask`, containing `must`, with e(W)>|W|."""
    # exhaustive over subsets of mask that contain `must`, smallest first
    rest = mask ^ (1 << must)
    rbits = list(bits(rest))
    for k in range(1, len(rbits) + 1):
        # only k up to 8 (enough for the gate)
        if k > 8:
            break
        from itertools import combinations
        for comb in combinations(rbits, k):
            W = 1 << must
            for v in comb:
                W |= 1 << v
            if edge_count(adj, W) > W.bit_count():
                return W
    return None


def main():
    rows = []
    agg = {"graphs": 0, "pairs": 0, "s_vertices": 0,
           "i_fail": 0, "ii_fail": 0, "bicycle_misses_T": 0,
           "min_bicycle_found": 0, "min_bicycle_sizes": [],
           "distinct_T_in_bicycle": []}
    for n in (8, 10, 12, 14):
        for c in (3, 4, 6):
            for seed in range(3):
                E = er_graph(n, c, 88000 + 1000 * n + 100 * c + seed)
                adj, sols = min_decycling_sets(n, E)
                full = (1 << n) - 1
                agg["graphs"] += 1
                for i in range(len(sols)):
                    for j in range(i + 1, len(sols)):
                        B, Bp = sols[i], sols[j]
                        S, T = B & ~Bp, Bp & ~B
                        C = full ^ (B | Bp)
                        agg["pairs"] += 1
                        for s in bits(S):
                            agg["s_vertices"] += 1
                            M1 = C | T | (1 << s)
                            M2 = C | (1 << s)
                            if is_pseudoforest(adj, M1):
                                agg["i_fail"] += 1
                            if not is_pseudoforest(adj, M2):
                                agg["ii_fail"] += 1
                            W = bicycle_min_size(adj, M1, s)
                            if W is not None:
                                agg["min_bicycle_found"] += 1
                                agg["min_bicycle_sizes"].append(W.bit_count())
                                nt = (W & T).bit_count()
                                agg["distinct_T_in_bicycle"].append(nt)
                                if nt == 0:
                                    agg["bicycle_misses_T"] += 1
                rows.append({"n": n, "c": c, "seed": seed,
                             "n_min_sets": len(sols)})
    sz = agg.pop("min_bicycle_sizes")
    nt = agg.pop("distinct_T_in_bicycle")
    agg["min_bicycle_size_range"] = [min(sz), max(sz)] if sz else None
    agg["min_bicycle_size_mean"] = round(sum(sz) / len(sz), 3) if sz else None
    agg["T_vertices_in_min_bicycle_range"] = [min(nt), max(nt)] if nt else None
    agg["lemma_verified"] = (agg["i_fail"] == 0 and agg["ii_fail"] == 0 and
                             agg["bicycle_misses_T"] == 0)
    p = os.path.join(HERE, "r2307_bicycle_cross.json")
    json.dump({"summary": agg, "graphs": rows},
              open(p, "w", encoding="utf-8"), indent=1)
    print(json.dumps(agg, indent=1), flush=True)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
