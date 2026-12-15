#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Test deterministic symmetric-difference bounds by cycle packing and cycle rank."""
import itertools
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import pf_mask, max_pf_sets, nu_cycles  # noqa: E402


def main():
    counts = {"graphs": 0, "two": 0, "d_gt_nu": 0, "d_gt_2nu": 0, "d_gt_3nu": 0}
    worst = []
    for n in range(4, 8):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        total = 1 << len(pairs)
        stride = 1 if n <= 5 else (11 if n == 6 else 101)
        for code in range(0, total, stride):
            edges = [pairs[i] for i in range(len(pairs)) if code >> i & 1]
            if len(edges) < n:
                continue
            K, sets = max_pf_sets(n, edges)
            if len(sets) < 2:
                continue
            d = max((a & ~b).bit_count() for a in sets for b in sets)
            nu = nu_cycles(n, edges)
            counts["graphs"] += 1
            counts["two"] += 1
            counts["d_gt_nu"] += d > nu
            counts["d_gt_2nu"] += d > 2 * nu
            counts["d_gt_3nu"] += d > 3 * nu
            if d > 2 * nu:
                worst.append((d, nu, n, edges, K, len(sets)))
    print(counts)
    print("d>2nu witnesses", len(worst))
    for z in worst[:5]:
        print(z[:3], "K,nset", z[4:], "edges", z[3])


if __name__ == "__main__":
    main()
