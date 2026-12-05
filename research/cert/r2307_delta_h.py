# -*- coding: utf-8 -*-
"""R2307: exact Hamming diameter of maximum pseudoforests / minimum decycling sets.

Object (R2240-A/R2271-A): PF_K = {A subset V : |A|=K, G[A] pseudoforest},
delta_H = max_{A,A' in PF_K} |A symmetric-difference A'|, equivalently
delta_H = max_{B,B' min decycling sets} |B xor B'|.

Algorithm (independent of subset enumeration): exact FPT branching on cycles.
  * A vertex set B is a decycling set iff every component of G[V-B] has
    cyclomatic number <= 1 (pseudoforest).
  * If some component has >= 2 cycles, every decycling set must contain at
    least one vertex of any chosen cycle in it.  Branch on that cycle.
  * A greedy upper bound + depth pruning makes the search exact and finite;
    a visited-state memo avoids recomputation; solutions deduplicated by mask.

Also verifies delta_H(G) = delta_H(C_2(G)) on small graphs (R2306-A(iv) queue).

Output: research/cert/r2307_delta_h.json
"""
import json
import math
import os
import sys
from collections import deque

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def er_graph(n, c, seed):
    rng = np.random.default_rng(seed)
    return [(i, j) for i in range(n) for j in range(i + 1, n)
            if rng.random() < c / n]


def core_of(n, edges):
    deg = [0] * n
    adj = [[] for _ in range(n)]
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
        adj[u].append(v)
        adj[v].append(u)
    alive = [True] * n
    q = deque(i for i in range(n) if deg[i] <= 1)
    while q:
        v = q.popleft()
        if not alive[v] or deg[v] > 1:
            continue
        alive[v] = False
        for w in adj[v]:
            if alive[w]:
                deg[w] -= 1
                if deg[w] <= 1:
                    q.append(w)
    keep = [i for i in range(n) if alive[i]]
    idx = {v: k for k, v in enumerate(keep)}
    E2 = [(idx[u], idx[v]) for u, v in edges if alive[u] and alive[v]]
    return len(keep), E2


def build(n, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def edge_count(adj, mask):
    return sum((adj[v] & mask).bit_count() for v in bits(mask)) // 2


def minimal_bicycle(adj, comp):
    """minimal vertex set S (inside a bad component) with e(S) > |S|.

    Every decycling set must delete >=1 vertex of S, since a pseudoforest is
    exactly a (1,1)-sparse graph (bicircular-matroid independent set).  Branching
    on a single CYCLE would NOT be exhaustive: one cycle per component is allowed.
    """
    S = comp
    improved = True
    while improved:
        improved = False
        for v in bits(S):
            S2 = S ^ (1 << v)
            if edge_count(adj, S2) > S2.bit_count():
                S = S2
                improved = True
                break
    return list(bits(S))


def bad_component(adj, alive):
    """return (comp_mask, cycle vertices) for a component with >=2 cycles, else None."""
    seen = 0
    for s in bits(alive):
        if (seen >> s) & 1:
            continue
        comp = 0
        stack = [s]
        seen |= 1 << s
        while stack:
            v = stack.pop()
            comp |= 1 << v
            for w in bits(adj[v] & alive & ~seen):
                seen |= 1 << w
                stack.append(w)
        nv = comp.bit_count()
        ne = edge_count(adj, comp)
        if ne - nv + 1 >= 2:
            return minimal_bicycle(adj, comp)
    return None


def greedy_upper(adj, n):
    alive = (1 << n) - 1
    B = 0
    s = 0
    while True:
        r = bad_component(adj, alive)
        if r is None:
            return s, B
        bicycle = r
        best = max(bicycle, key=lambda v: (adj[v] & alive).bit_count())
        alive &= ~(1 << best)
        B |= 1 << best
        s += 1
        if s > n:
            return n, B


def all_min_decycling(adj, n, cap=60000):
    ub, _ = greedy_upper(adj, n)
    best = [ub]
    sols = set()
    memo = set()
    nodes = [0]

    def dfs(alive, B, depth):
        nodes[0] += 1
        if len(sols) > cap:
            return
        key = (alive, depth)
        if key in memo:
            return
        memo.add(key)
        r = bad_component(adj, alive)
        if r is None:
            if depth < best[0]:
                best[0] = depth
                sols.clear()
                sols.add(B)
            elif depth == best[0]:
                sols.add(B)
            return
        if depth + 1 > best[0]:
            return
        bicycle = r
        # branch on the minimal bicycle; order by degree (fail-first)
        order = sorted(bicycle, key=lambda v: -(adj[v] & alive).bit_count())
        for v in order:
            dfs(alive & ~(1 << v), B | (1 << v), depth + 1)

    dfs((1 << n) - 1, 0, 0)
    return best[0], sols, nodes[0], len(memo)


def delta_h(sols):
    L = list(sols)
    if len(L) <= 1:
        return 0
    d = 0
    for i in range(len(L)):
        for j in range(i + 1, len(L)):
            x = (L[i] ^ L[j]).bit_count()
            if x > d:
                d = x
    return d


def brute_delta_h(n, edges):
    """INDEPENDENT engine: exhaustive vertex-subset enumeration + DSU cyclomatic."""
    E = list(edges)
    best = -1
    sols = []
    for A in range(1 << n):
        k = A.bit_count()
        if k < best:
            continue
        par = list(range(n))
        cyc = [0] * n

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        ok = True
        for u, v in E:
            if not ((A >> u) & 1 and (A >> v) & 1):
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
        if k > best:
            best = k
            sols = [A]
        elif k == best:
            sols.append(A)
    full = (1 << n) - 1
    B = [full ^ A for A in sols]
    d = max(((B[i] ^ B[j]).bit_count()
             for i in range(len(B)) for j in range(i + 1, len(B))), default=0)
    return n - best, len(sols), d


def one(name, n, edges):
    adj = build(n, edges)
    s, sols, nodes, memo = all_min_decycling(adj, n)
    return {"name": name, "n": n, "m": len(edges), "E0": s,
            "n_optima": len(sols), "delta_H": delta_h(sols),
            "delta_H_over_n": delta_h(sols) / n if n else 0,
            "delta_H_over_logn": delta_h(sols) / math.log(n + 1) if n > 1 else 0,
            "search_nodes": nodes, "memo": memo,
            "capped": len(sols) > 60000}


def main():
    out = []
    # independent engine cross-check (exhaustive subsets)
    checks = []
    for n in (9, 11, 13):
        for c in (3, 4, 6):
            for seed in range(2):
                E = er_graph(n, c, 77000 + 100 * n + 10 * c + seed)
                f = one(f"chk_n{n}_c{c}_s{seed}", n, E)
                bE, bN, bD = brute_delta_h(n, E)
                checks.append({"n": n, "c": c, "seed": seed,
                               "fpt_E0": f["E0"], "brute_E0": bE,
                               "fpt_nopt": f["n_optima"], "brute_nopt": bN,
                               "fpt_dH": f["delta_H"], "brute_dH": bD,
                               "agree": (f["E0"] == bE and
                                         f["n_optima"] == bN and
                                         f["delta_H"] == bD)})
    print("crosscheck", sum(x["agree"] for x in checks), "/", len(checks),
          flush=True)
    assert all(x["agree"] for x in checks), [x for x in checks if not x["agree"]][:3]
    for n in (12, 16, 20, 24, 28, 32, 36):
        for c in (3, 4):
            for seed in range(4):
                E = er_graph(n, c, 2307000 + 1000 * n + 100 * c + seed)
                r = one(f"ER_n{n}_c{c}_s{seed}", n, E)
                out.append(r)
                print(r["name"], "E0", r["E0"], "nopt", r["n_optima"],
                      "dH", r["delta_H"], "nodes", r["search_nodes"], flush=True)
    # core invariance check on small graphs
    inv = []
    for n in (12, 16, 20):
        for c in (3, 4):
            E = er_graph(n, c, 99000 + 100 * n + c)
            full = one(f"full_n{n}_c{c}", n, E)
            nc, E2 = core_of(n, E)
            cr = one(f"core_n{n}_c{c}", nc, E2) if 0 < nc <= 20 else None
            inv.append({"n": n, "c": c, "n_core": nc,
                        "delta_full": full["delta_H"],
                        "delta_core": cr["delta_H"] if cr else None,
                        "E0_full": full["E0"],
                        "E0_core": cr["E0"] if cr else None})
            print("core check", inv[-1], flush=True)
    summary = {
        "cases": len(out),
        "capped": sum(r["capped"] for r in out),
        "independent_crosscheck_all": all(x["agree"] for x in checks),
        "crosscheck_cases": len(checks),
        "core_identity_all": all(x["delta_core"] is None or
                                 x["delta_full"] == x["delta_core"] for x in inv),
        "core_E0_all": all(x["E0_core"] is None or
                           x["E0_full"] == x["E0_core"] for x in inv),
        "by_n": {str(n): {"mean_dH": round(float(np.mean(
            [r["delta_H"] for r in out if r["n"] == n])), 3),
            "max_dH": max(r["delta_H"] for r in out if r["n"] == n),
            "mean_nopt": round(float(np.mean(
                [r["n_optima"] for r in out if r["n"] == n])), 1),
            "max_dH_over_n": round(max(r["delta_H_over_n"]
                                       for r in out if r["n"] == n), 4)}
                 for n in (12, 16, 20, 24, 28, 32, 36)},
        "core_checks": inv,
    }
    p = os.path.join(HERE, "r2307_delta_h.json")
    json.dump({"summary": summary, "detail": out},
              open(p, "w", encoding="utf-8"), indent=1)
    print(json.dumps(summary, indent=1), flush=True)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
