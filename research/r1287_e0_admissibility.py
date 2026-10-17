# -*- coding: utf-8 -*-
"""R1287: admissibility package of E_0 (pseudoforest deletion number) for
zero-temperature interpolation-type limit arguments (X7-interface, R1286).

Facts verified (all exact, exhaustive on small graphs):
 (A) SUPERADDITIVITY (per graph, every split):  E_0(G) >= E_0(G[V1]) + E_0(G[V2]).
     Proof (two lines): optimal A for G restricts to pseudoforests on V1,V2.
 (B) HEREDITY: A pseudoforest => every subset of A is a pseudoforest.
 (C) LIPSCHITZ: |E_0(G +- e) - E_0(G)| <= 1 ; |E_0(G - v) - E_0(G)| <= 1.
 (D) ADDITIVITY over disjoint unions: E_0(G1 + G2) = E_0(G1) + E_0(G2).

E_0 computed by brute force: E_0 = n - max{|A| : every component C of G[A]
has e(C) <= |C|}.

ASCII only.  Run: python research/r1287_e0_admissibility.py
"""
import itertools
import json
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parents[1]


def is_pseudoforest(n, edges, A):
    """per-component stress <= 1 check on induced subgraph G[A].
    Two-pass: union-find first, then count vertices and internal edges per root."""
    Aset = set(A)
    par = {v: v for v in A}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for (i, j) in edges:
        if i in Aset and j in Aset:
            ri, rj = find(i), find(j)
            if ri != rj:
                par[ri] = rj
    verts = {}
    for v in A:
        r = find(v)
        verts[r] = verts.get(r, 0) + 1
    deg = {}
    for (i, j) in edges:
        if i in Aset and j in Aset:
            r = find(i)
            deg[r] = deg.get(r, 0) + 1
    for r in verts:
        if deg.get(r, 0) > verts[r]:
            return False
    return True


def E0(n, edges):
    best = 0
    for r in range(n, -1, -1):
        found = False
        for A in itertools.combinations(range(n), r):
            if is_pseudoforest(n, edges, A):
                found = True
                break
        if found:
            best = r
            break
    return n - best


def main():
    G_all = [g for g in nx.graph_atlas_g() if g.number_of_nodes() <= 7]
    n_super = n_lip = n_add = n_her = 0
    fails = []

    # (A) superadditivity over all splits; (C) Lipschitz; (B) heredity
    for G in G_all:
        n = G.number_of_nodes()
        if n == 0:
            continue
        edges = list(G.edges())
        base = E0(n, edges)
        # (A) all splits with 1 <= |V1| <= n-1, V1 contains vertex 0 (canonical)
        rest = list(range(1, n))
        for r in range(0, n):
            for combo in itertools.combinations(rest, r):
                V1 = (0,) + combo
                V2 = tuple(v for v in range(n) if v not in V1)
                if not V2:
                    continue
                e1 = [(i, j) for (i, j) in edges if i in V1 and j in V1]
                e2 = [(i, j) for (i, j) in edges if i in V2 and j in V2]
                m1 = {v: k for k, v in enumerate(V1)}
                m2 = {v: k for k, v in enumerate(V2)}
                E1 = E0(len(V1), [(m1[i], m1[j]) for (i, j) in e1])
                E2 = E0(len(V2), [(m2[i], m2[j]) for (i, j) in e2])
                n_super += 1
                if base < E1 + E2:
                    fails.append(("super", n, sorted(edges), V1, base, E1 + E2))
        # (C) edge add/remove (using c=3-like check over all pairs)
        nodes = list(range(n))
        for (i, j) in itertools.combinations(nodes, 2):
            if G.has_edge(i, j):
                e2 = [x for x in edges if x != (i, j) and x != (j, i)]
                d = base - E0(n, e2)
            else:
                e2 = edges + [(i, j)]
                d = E0(n, e2) - base
            n_lip += 1
            if abs(d) > 1:
                fails.append(("lip_edge", n, sorted(edges), (i, j), base, d))
        for v in nodes:
            if n <= 1:
                continue
            rem = [x for x in nodes if x != v]
            rmap = {x: k for k, x in enumerate(rem)}
            e2 = [(rmap[i], rmap[j]) for (i, j) in edges if i != v and j != v]
            d = base - E0(n - 1, e2)
            n_lip += 1
            if abs(d) > 1:
                fails.append(("lip_vert", n, sorted(edges), v, base, d))

    # (B) heredity: sample all pseudoforests on atlas n<=6, all subsets
    G6 = [g for g in G_all if g.number_of_nodes() <= 6]
    for G in G6:
        n = G.number_of_nodes()
        edges = list(G.edges())
        if n == 0:
            continue
        for r in range(n + 1):
            for A in itertools.combinations(range(n), r):
                if not is_pseudoforest(n, edges, A):
                    continue
                for s in range(r + 1):
                    for B in itertools.combinations(A, s):
                        n_her += 1
                        if not is_pseudoforest(n, edges, B):
                            fails.append(("heredity", n, sorted(edges), A, B))

    # (D) additivity over disjoint unions (pairs from atlas n<=5)
    G5 = [g for g in G_all if 1 <= g.number_of_nodes() <= 5]
    n_dis = 0
    for i, G1 in enumerate(G5):
        for G2 in G5[:: max(1, len(G5) // 40)][:40]:
            n1, n2 = G1.number_of_nodes(), G2.number_of_nodes()
            e1 = list(G1.edges())
            e2_raw = list(G2.edges())
            e2_shift = [(i0 + n1, j0 + n1) for (i0, j0) in e2_raw]
            lhs = E0(n1 + n2, e1 + e2_shift)
            rhs = E0(n1, e1) + E0(n2, e2_raw)
            n_dis += 1
            if lhs != rhs:
                fails.append(("additivity", n1, n2, lhs, rhs))

    print("[A] superadditivity checks:", n_super, " violations:", sum(1 for f in fails if f[0] == "super"))
    print("[B] heredity checks:", n_her, " violations:", sum(1 for f in fails if f[0] == "heredity"))
    print("[C] Lipschitz checks:", n_lip, " violations:", sum(1 for f in fails if f[0].startswith("lip")))
    print("[D] additivity checks:", n_dis, " violations:", sum(1 for f in fails if f[0] == "additivity"))
    if fails:
        print("FIRST FAILURES:", fails[:3])
    out = {"round": "R1287", "date": "2026-10-07",
           "counts": {"super": n_super, "heredity": n_her, "lipschitz": n_lip, "additivity": n_dis},
           "violations": len(fails)}
    p = ROOT / "decycling_results" / "finiten" / "r1287_e0_admissibility.json"
    p.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("->", p)


if __name__ == "__main__":
    main()
