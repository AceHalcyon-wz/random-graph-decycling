#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Find a block with phi=E0 and multiple maximum pseudoforests."""
import itertools
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import pf_mask  # noqa: E402


def forest_mask(n, edges, mask):
    return pf_mask(n, edges, mask) and all(
        not ((mask >> a & 1) and (mask >> b & 1) and False) for a, b in [])


def is_forest(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for a, b in edges:
        if not ((mask >> a & 1) and (mask >> b & 1)):
            continue
        ra, rb = find(a), find(b)
        if ra == rb:
            return False
        par[rb] = ra
    return True


def counts(n, edges, predicate):
    best = -1
    sols = []
    for mask in range(1 << n):
        k = mask.bit_count()
        if k < best or not predicate(n, edges, mask):
            continue
        if k > best:
            best = k; sols = [mask]
        else:
            sols.append(mask)
    return best, sols


def main():
    for n in range(4, 8):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        stride = 1 if n <= 6 else 31
        for code in range(0, 1 << len(pairs), stride):
            edges = [pairs[i] for i in range(len(pairs)) if code >> i & 1]
            Kpf, pf_sets = counts(n, edges, pf_mask)
            Kf, f_sets = counts(n, edges, is_forest)
            if Kpf == Kf and len(pf_sets) > 1 and Kpf < n:
                print("FOUND n", n, "K", Kpf, "Npf", len(pf_sets),
                      "Nf", len(f_sets), "m", len(edges), "edges", edges,
                      "pf_sets", pf_sets[:8])
                return edges
        print("finished n", n)
    print("none")


if __name__ == "__main__":
    main()
