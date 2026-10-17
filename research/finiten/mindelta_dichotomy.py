# -*- coding: utf-8 -*-
"""min-delta dichotomy: skeleton girth (min # branching vertices on a cycle)
across the gap=Theta(n) vs gap=O(1) dichotomy (R588).

Purpose: show that min delta(C) alone does NOT separate the two regimes --
both ER 2-core (gap=O(1)) and the K_{2,3} chain/ring (gap=Theta(n)) have
min delta = 2.  The discriminating quantity is the PHASE (s(F) != 0): on the
chain/ring the short theta cycles are phase-LOCKED (s=0) by the cut-vertices,
so the non-trivial cycle is the whole chain (delta=Theta(n)); on ER the short
cycles are phase-FREE.  This pins L1.5 (phase freedom) as the essential
condition, exactly as R305 stated.

Graphs:
  1. K_{2,3}   : single theta (2 hubs deg 3 + 3 spokes deg 2)
  2. vchain(k) : k K_{2,3} blocks joined at cut-vertices (R267)
  3. ring(k)   : k K_{2,3} blocks in a cycle (R268)
  4. K_n       : complete graph (dense, gap=Theta(n), R192)
  5. grid(m,m) : 2D grid (bounded degree, no bridge, gap~0, R192)

Output JSON: decycling_results/finiten/mindelta_dichotomy.json
"""
import sys
import os
import json
from collections import defaultdict, deque

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from research.finiten.skeleton_girth import skeleton_girth


def build_adj(edges, n):
    adj = defaultdict(list)
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    return adj


def deg_of(adj, n):
    return {v: len(adj[v]) for v in range(n)}


def k23():
    """K_{2,3}: hubs 0,1 (deg 3); spokes 2,3,4 (deg 2), each spoke joined to both hubs."""
    edges = [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)]
    return edges, 5


def vchain(k):
    """Chain of k K_{2,3} blocks joined at cut-vertices (R267): block i has
    hubs (a_i, a_{i+1}) and 3 spokes; a_{i+1} shared with next block."""
    edges = []
    hub = 0  # current vertex id
    first_hub = 0
    for i in range(k):
        # block hubs: a_i (= hub) and a_{i+1} (= hub+1)
        a, b = hub, hub + 1
        for _ in range(3):
            edges.append((a, hub + 2))
            edges.append((b, hub + 2))
            hub += 1  # each spoke is a new vertex
        # advance: b becomes the next block's a
        hub = b
    # final hub id = k (since each block adds 1 hub + 3 spokes)
    n = 2 + 3 * k  # k+1 hubs + 3k spokes
    return edges, n


def ring(k):
    """Ring of k K_{2,3} blocks (R268): block i has hubs (a_i, a_{i+1 mod k}) + 3 spokes."""
    edges = []
    hubs = list(range(k))  # k hub vertices in a cycle
    nxt = k  # spoke ids start at k
    for i in range(k):
        a, b = hubs[i], hubs[(i + 1) % k]
        for _ in range(3):
            edges.append((a, nxt))
            edges.append((b, nxt))
            nxt += 1
    n = k + 3 * k
    return edges, n


def kn(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)], n


def grid(m):
    edges = []
    for i in range(m):
        for j in range(m):
            v = i * m + j
            if j + 1 < m:
                edges.append((v, v + 1))
            if i + 1 < m:
                edges.append((v, v + m))
    return edges, m * m


def main():
    cases = [
        ("K23", k23()),
        ("vchain_k4", vchain(4)),
        ("vchain_k8", vchain(8)),
        ("ring_k4", ring(4)),
        ("ring_k8", ring(8)),
        ("K6", kn(6)),
        ("K10", kn(10)),
        ("grid_5x5", grid(5)),
        ("grid_9x9", grid(9)),
    ]
    out = {"meta": {"task": "min-delta dichotomy (R588)", "date": "2026-09-07"},
           "cases": {}}
    print(f"{'graph':14s} {'n':>4s} {'min_delta':>9s} {'note':s}")
    for name, (edges, n) in cases:
        adj = build_adj(edges, n)
        deg = deg_of(adj, n)
        alive_ids = list(range(n))
        girth, B = skeleton_girth(adj, deg, alive_ids)
        note = ("gap=O(1) regime" if name.startswith("grid") else
                "gap=Theta(n) regime" if name in ("vchain_k4", "vchain_k8",
                "ring_k4", "ring_k8", "K6", "K10") else "base theta")
        out["cases"][name] = {"n": n, "min_delta": girth, "B": B, "note": note}
        print(f"{name:14s} {n:4d} {girth:9d}   {note}")
    out_dir = os.path.join(ROOT, "decycling_results", "finiten")
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "mindelta_dichotomy.json"), "w",
              encoding="utf-8") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    print("wrote mindelta_dichotomy.json")


if __name__ == "__main__":
    main()
