#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Compute maximum disjoint non-pseudoforest witness packing beta and delta_H exactly."""
import random
import sys
import time
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import pf_mask, max_pf_sets  # noqa: E402


def witness_masks(n, edges):
    nonpf = []
    for mask in range(1, 1 << n):
        if not pf_mask(n, edges, mask):
            nonpf.append(mask)
    witnesses = []
    for mask in nonpf:
        minimal = True
        rest = mask
        while rest:
            bit = rest & -rest
            if not pf_mask(n, edges, mask ^ bit):
                minimal = False
                break
            rest ^= bit
        if minimal:
            witnesses.append(mask)
    return witnesses


def beta_packing(n, edges, wsets=None):
    if wsets is None:
        wsets = witness_masks(n, edges)
    by_v = [[] for _ in range(n)]
    for w in wsets:
        r = w
        while r:
            b = r & -r
            by_v[b.bit_length() - 1].append(w)
            r ^= b
    full = (1 << n) - 1

    @lru_cache(None)
    def dp(avail):
        if not avail:
            return 0
        # branch on the lowest available vertex; either it is unused or choose a witness containing it
        b = avail & -avail
        v = b.bit_length() - 1
        best = dp(avail ^ b)
        for w in by_v[v]:
            if w & avail == w:
                val = 1 + dp(avail ^ w)
                if val > best:
                    best = val
        return best

    return dp(full)


def evaluate(n, edges):
    K, sets = max_pf_sets(n, edges)
    if len(sets) < 2:
        return None
    d = max((a & ~b).bit_count() for a in sets for b in sets)
    if d == 0:
        return None
    ws = witness_masks(n, edges)
    beta = beta_packing(n, edges, ws)
    return d, beta, K, len(sets), len(ws)


def main():
    rng = random.Random(24661)
    rows = []
    t0 = time.time()
    # exhaustive n<=5; sampled n=6,7; random sparse/dense n=8..13
    for n in range(4, 14):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        if n <= 6:
            codes = range(1 << len(pairs))
            stride = 1 if n <= 5 else 13
            codes = range(0, 1 << len(pairs), stride)
        else:
            codes = None
        if codes is not None:
            for code in codes:
                edges = [pairs[i] for i in range(len(pairs)) if code >> i & 1]
                if len(edges) < n:
                    continue
                out = evaluate(n, edges)
                if out:
                    d, beta, K, ns, nw = out
                    rows.append((d / max(beta, 1), d, beta, n, K, ns, edges))
        else:
            trials = {7: 300, 8: 200, 9: 120, 10: 70, 11: 35, 12: 18, 13: 8}[n]
            for _ in range(trials):
                # mix ER sparse, near-threshold, dense, and planted disjoint cliques
                mode = rng.random()
                if mode < 0.55:
                    c = rng.choice((2.5, 3, 4, 6, 9))
                    p = c / n
                    edges = [e for e in pairs if rng.random() < p]
                elif mode < 0.8:
                    m = rng.randint(n, min(2 * n, len(pairs)))
                    edges = rng.sample(pairs, m)
                else:
                    edges = [e for e in pairs if rng.random() < rng.uniform(0.35, 0.8)]
                if len(edges) < n:
                    continue
                out = evaluate(n, edges)
                if out:
                    d, beta, K, ns, nw = out
                    rows.append((d / max(beta, 1), d, beta, n, K, ns, edges))
        print("finished n", n, "rows", len(rows), "elapsed", round(time.time() - t0, 1), flush=True)
    rows.sort(reverse=True, key=lambda z: z[0])
    print("top ratios d/beta:")
    for z in rows[:20]:
        print(z[:6], "m", len(z[6]))
    for C in (1, 2, 3, 4):
        bad = [z for z in rows if z[1] > C * z[2]]
        print("d >", C, "beta:", len(bad))
        if bad and C == 3:
            z = bad[0]
            print("COUNTEREXAMPLE", z[:6], "edges", z[6])
    for C in (0, 1, 2, 3):
        bad = [z for z in rows if z[1] > z[2] + C]
        print("d > beta +", C, ":", len(bad))
    for C in (0, 1, 2):
        bad = [z for z in rows if z[1] > 2 * z[2] + C]
        print("d > 2 beta +", C, ":", len(bad))
        if bad:
            z = max(bad, key=lambda z: z[1] - 2 * z[2] - C)
            print(" first worst", z[:6], "edges", z[6])
    z = max(rows, key=lambda z: z[1] - z[2])
    print("max d-beta", z[1] - z[2], z[:6], "m", len(z[6]))


if __name__ == "__main__":
    main()
