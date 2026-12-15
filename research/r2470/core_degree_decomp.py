#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Measure 2-core degree decomposition and exact cycle rank of residual sides."""
import random
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def core_2(n, edges):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    deg = [len(x) for x in adj]
    q = [v for v in range(n) if deg[v] <= 1]
    removed = [False] * n
    for v in q:
        if removed[v]:
            continue
        removed[v] = True
        for w in adj[v]:
            if not removed[w]:
                deg[w] -= 1
                if deg[w] <= 1:
                    q.append(w)
    core = [v for v in range(n) if not removed[v]]
    return core, adj


def cyclomatic_deletion_upper(vertices, edges):
    """For each component, deleting r=e-v+1 vertices makes it a forest.
    A pseudoforest needs only max(0,e-v) deletions, one less per cyclic component.
    Return sum e-v+1 and sum max(0,e-v), both explicit feasible costs when deleting
    arbitrary vertices from each independent cycle (upper bounds on optimum).
    """
    vs = set(vertices)
    par = {v: v for v in vs}
    sz = {v: 1 for v in vs}
    ec = {v: 0 for v in vs}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x

    for a, b in edges:
        if a not in vs or b not in vs:
            continue
        ra, rb = find(a), find(b)
        if ra == rb:
            ec[ra] += 1
        else:
            par[rb] = ra; sz[ra] += sz[rb]; ec[ra] += ec[rb] + 1
    roots = {find(v) for v in vs}
    forest_cost = 0
    pf_cost = 0
    for r in roots:
        v = sz[r]; e = ec[r]
        forest_cost += max(0, e - v + 1)
        pf_cost += max(0, e - v)
    return forest_cost, pf_cost, len(roots)


def main():
    rng = random.Random(24701)
    n = 20000
    for c in (3.0, 4.0):
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                 if rng.random() < c / n]
        core, adj = core_2(n, edges)
        cs = set(core)
        bins = {k: 0 for k in range(2, 11)}
        for v in core:
            k = min(len(adj[v] & cs), 10)
            bins[k] += 1
        high = {v for v in core if len(adj[v] & cs) >= 4}
        low = cs - high
        ef = [e for e in edges if e[0] in low and e[1] in low]
        fc, pc, ncomp = cyclomatic_deletion_upper(low, ef)
        # Delete all high core vertices, then make low side pseudoforest; outside core free.
        total_pf = len(high) + pc
        total_forest = len(high) + fc
        print("c", c, "core", len(core) / n, "bins", bins,
              "high", len(high) / n, "low", len(low) / n,
              "low comps", ncomp, "low pf cost", pc / n,
              "total feasible E0 pf<= ", total_pf / n,
              "forest<=", total_forest / n, flush=True)


if __name__ == "__main__":
    main()
