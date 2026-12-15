#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Online vertex-order greedy: keep v iff kept+{v} induces a pseudoforest."""
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import pf_mask  # noqa: E402


def greedy(n, edges, order):
    kept = 0
    deleted = []
    for v in order:
        trial = kept | (1 << v)
        if pf_mask(n, edges, trial):
            kept = trial
        else:
            deleted.append(v)
    assert pf_mask(n, edges, kept)
    return len(deleted), kept


def main():
    rng = random.Random(2470)
    for n in (10, 14, 20):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for c in (3.0, 4.0):
            vals = []
            for rep in range(5):
                edges = [e for e in pairs if rng.random() < c / n]
                deg = [0] * n
                for a, b in edges:
                    deg[a] += 1; deg[b] += 1
                d1, _ = greedy(n, edges, sorted(range(n), key=lambda v: -deg[v]))
                order = list(range(n)); rng.shuffle(order)
                d2, _ = greedy(n, edges, order)
                vals.append((d1 / n, d2 / n))
            print("n", n, "c", c, "degree/random E0 frac", vals, flush=True)


if __name__ == "__main__":
    main()
