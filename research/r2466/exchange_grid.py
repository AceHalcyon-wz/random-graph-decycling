#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Max-common optimal pair: complete S x T exchange-witness grid."""
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import max_pf_sets  # noqa: E402
from research.r2466.beta_packing import witness_masks  # noqa: E402


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def cycle_through_both(n, edges, W, s, t):
    """Two internally vertex-disjoint s-t paths inside W, vertex-capacity Menger by brute DFS."""
    adj = [[] for _ in range(n)]
    for a, b in edges:
        if W >> a & 1 and W >> b & 1:
            adj[a].append(b); adj[b].append(a)
    # enumerate simple s-t paths, then test disjointness of internal vertices
    paths = []

    def dfs(x, seen, path):
        if x == t:
            paths.append(path[:])
            return
        for y in adj[x]:
            if y == s or (seen >> y & 1):
                continue
            dfs(y, seen | (1 << y), path + [y])

    dfs(s, 1 << s, [s])
    for p in paths:
        internal_p = set(p[1:-1])
        for q in paths:
            internal_q = set(q[1:-1])
            if internal_p.isdisjoint(internal_q):
                # if same path reversed? p=q then internal overlap unless no internal vertices;
                # direct edge duplicated not present in simple graph, so require distinct edges
                if p != q:
                    return True
    return False


def main():
    rng = random.Random(246617)
    stats = {"graphs": 0, "pairs": 0, "grid_missing": 0, "st_common_cycle": 0,
             "witnesses": 0}
    for n in range(5, 13):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for it in range(80):
            c = rng.choice((3, 4, 6, 9))
            edges = [e for e in pairs if rng.random() < c / n]
            if len(edges) < n:
                continue
            K, sets = max_pf_sets(n, edges)
            if len(sets) < 2 or len(sets) > 600:
                continue
            full = (1 << n) - 1
            Bs = [full ^ A for A in sets]
            best = None
            for i, B in enumerate(Bs):
                for Bp in Bs[i + 1:]:
                    common = (B & Bp).bit_count()
                    if best is None or common > best[0]:
                        best = (common, B, Bp)
            _, B, Bp = best
            S = B & ~Bp
            T = Bp & ~B
            if not S or not T:
                continue
            stats["graphs"] += 1
            stats["pairs"] += 1
            ws = witness_masks(n, edges)
            for s in bits(S):
                for t in bits(T):
                    smask, tmask = 1 << s, 1 << t
                    cand = [W for W in ws if W & S == smask and W & T == tmask]
                    if not cand:
                        stats["grid_missing"] += 1
                        print("MISSING", n, s, t, "edges", edges, "B", bin(B),
                              "Bp", bin(Bp), flush=True)
                        return
                    W = min(cand, key=lambda x: x.bit_count())
                    stats["witnesses"] += 1
                    if cycle_through_both(n, edges, W, s, t):
                        stats["st_common_cycle"] += 1
        print("n", n, stats, flush=True)
    print("FINAL", stats)


if __name__ == "__main__":
    main()
