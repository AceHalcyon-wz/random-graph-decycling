#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Per-optimal-pair test: d <= 2 beta_H+1 and component-resolved variants."""
import random
import sys
import time
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import max_pf_sets  # noqa: E402
from research.r2466.beta_packing import witness_masks  # noqa: E402


def packing_in_universe(n, ws, universe):
    ws = [w for w in ws if w & ~universe == 0]
    if not ws:
        return 0
    by_v = [[] for _ in range(n)]
    for w in ws:
        r = w
        while r:
            b = r & -r
            by_v[b.bit_length() - 1].append(w)
            r ^= b

    @lru_cache(None)
    def dp(avail):
        if not avail:
            return 0
        b = avail & -avail
        v = b.bit_length() - 1
        best = dp(avail ^ b)
        for w in by_v[v]:
            if w & avail == w:
                best = max(best, 1 + dp(avail ^ w))
        return best

    return dp(universe)


def components(n, edges, universe):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for a, b in edges:
        if (universe >> a & 1) and (universe >> b & 1):
            ra, rb = find(a), find(b)
            if ra != rb:
                par[rb] = ra
    roots = {}
    r = universe
    while r:
        b = r & -r
        v = b.bit_length() - 1
        roots.setdefault(find(v), 0)
        roots[find(v)] |= b
        r ^= b
    return list(roots.values())


def main():
    rng = random.Random(246612)
    stats = {"graphs": 0, "pairs": 0, "viol_2b1": 0, "viol_3b": 0,
             "viol_b2q": 0, "max_ratio": 0.0}
    worst = None
    t0 = time.time()
    for n in range(5, 14):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        trials = {5: 300, 6: 500, 7: 500, 8: 400, 9: 300, 10: 200,
                  11: 120, 12: 60, 13: 30}[n]
        for it in range(trials):
            mode = rng.random()
            if mode < 0.45:
                c = rng.choice((2.5, 3, 4, 6, 8))
                edges = [e for e in pairs if rng.random() < c / n]
            elif mode < 0.8:
                m = rng.randint(n, min(n * n // 3, len(pairs)))
                edges = rng.sample(pairs, m)
            else:
                p = rng.uniform(0.25, 0.85)
                edges = [e for e in pairs if rng.random() < p]
            if len(edges) < n:
                continue
            K, sets = max_pf_sets(n, edges)
            if len(sets) < 2 or len(sets) > 500:
                continue
            full = (1 << n) - 1
            Bs = [full ^ A for A in sets]
            ws = witness_masks(n, edges)
            stats["graphs"] += 1
            pair_indices = list(range(len(Bs)))
            rng.shuffle(pair_indices)
            checked = 0
            for ii in pair_indices:
                for jj in range(ii + 1, len(Bs)):
                    B, Bp = Bs[ii], Bs[jj]
                    d = (B & ~Bp).bit_count()
                    if d == 0:
                        continue
                    common = B & Bp
                    Hmask = full ^ common
                    beta = packing_in_universe(n, ws, Hmask)
                    q = sum(1 for comp in components(n, edges, Hmask)
                            if comp & (B ^ Bp))
                    stats["pairs"] += 1
                    checked += 1
                    if d > 2 * beta + 1:
                        stats["viol_2b1"] += 1
                        worst = ("2b1", n, d, beta, q, edges, B, Bp)
                        print("VIOL 2b+1", worst[:5], flush=True)
                        print("edges", edges, "B", bin(B), "Bp", bin(Bp), flush=True)
                        return
                    if d > 3 * beta:
                        stats["viol_3b"] += 1
                    if d > beta + 2 * q:
                        stats["viol_b2q"] += 1
                    if beta:
                        stats["max_ratio"] = max(stats["max_ratio"], d / beta)
                    if checked >= 80:
                        break
                if checked >= 80:
                    break
        print("n", n, stats, "elapsed", round(time.time() - t0, 1), flush=True)
    print("FINAL", stats)
    if worst:
        print("worst", worst)


if __name__ == "__main__":
    main()
