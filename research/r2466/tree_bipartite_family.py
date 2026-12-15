#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Two-tree bipartite cross-edge family: d versus true cycle packing."""
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import max_pf_sets  # noqa: E402
from research.r2466.true_cycle_packing import nu_true  # noqa: E402


def build(d, r, rng, internal="path"):
    S = list(range(d)); T = list(range(d, 2 * d)); n = 2 * d
    edges = []
    for X in (S, T):
        if internal == "path":
            edges += [(X[i], X[i + 1]) for i in range(d - 1)]
        elif internal == "star" and d > 1:
            edges += [(X[0], X[i]) for i in range(1, d)]
    for s in S:
        for t in rng.sample(T, min(r, d)):
            edges.append((s, t))
    for t in T:
        # ensure each T has cross degree >=r by adding if needed
        deg = sum(1 for a, b in edges if a in S and b == t)
        for s in rng.sample(S, max(0, min(r - deg, d))):
            if (s, t) not in edges:
                edges.append((s, t))
    return n, sorted(set(edges))


def main():
    rng = random.Random(246615)
    rows = []
    for d in range(3, 9):
        for r in (2, 3, 4):
            for trial in range(3):
                n, edges = build(d, r, rng)
                K, sets = max_pf_sets(n, edges)
                Bs = [((1 << n) - 1) ^ A for A in sets]
                S = sum(1 << v for v in range(d))
                T = sum(1 << v for v in range(d, 2 * d))
                if S not in Bs or T not in Bs:
                    continue
                dm = max((B & ~Bp).bit_count() for B in Bs for Bp in Bs)
                nu = nu_true(n, edges)
                rows.append((d, dm, nu, K, len(sets), r, edges))
                print("d", d, "r", r, "K", K, "nsol", len(sets), "dmax", dm,
                      "nu", nu, "ratio", round(dm / max(nu, 1), 3), flush=True)
    print("max d/nu", max(z[1] / max(z[2], 1) for z in rows))
    print("max d-nu", max(z[1] - z[2] for z in rows))
    for C in (1, 2, 3):
        bad = [z for z in rows if z[1] > C * z[2] + 2]
        print("d >", C, "nu+2", len(bad))


if __name__ == "__main__":
    main()
