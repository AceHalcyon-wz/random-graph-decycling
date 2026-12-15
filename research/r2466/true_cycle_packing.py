#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""True vertex-disjoint simple-cycle packing nu and delta_H."""
import random
import sys
import time
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import max_pf_sets  # noqa: E402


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


def simple_cycle_masks(n, edges):
    cyc = []
    for mask in range(1 << n):
        if mask.bit_count() < 3 or is_forest(n, edges, mask):
            continue
        minimal = True
        r = mask
        while r:
            b = r & -r
            if not is_forest(n, edges, mask ^ b):
                minimal = False
                break
            r ^= b
        if minimal:
            cyc.append(mask)
    return cyc


def nu_true(n, edges, cycles=None):
    if cycles is None:
        cycles = simple_cycle_masks(n, edges)
    by_v = [[] for _ in range(n)]
    for w in cycles:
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

    return dp((1 << n) - 1)


def main():
    rng = random.Random(246613)
    rows = []
    t0 = time.time()
    # structured K4 locks and random graphs n<=11
    for d in (3, 4, 5):
        S = list(range(d)); T = list(range(d, 2 * d)); n = 2 * d
        edges = []
        for X in (S[:3], T[:3]):
            for i in range(3):
                for j in range(i + 1, 3):
                    edges.append((X[i], X[j]))
        for s in S:
            for t in T[:3]:
                edges.append((s, t))
        for t in T:
            for s in S[:3]:
                edges.append((s, t))
        K, sets = max_pf_sets(n, edges)
        if len(sets) > 1:
            dm = max((a & ~b).bit_count() for a in sets for b in sets)
            nu = nu_true(n, edges)
            rows.append((dm, nu, n, edges))
            print("K4lock d", d, "dmax", dm, "nu", nu)
    for n in range(5, 14):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        trials = 120 if n <= 8 else (60 if n <= 11 else 25)
        for _ in range(trials):
            c = rng.choice((2.5, 3, 4, 6, 9))
            edges = [e for e in pairs if rng.random() < c / n]
            if len(edges) < n:
                continue
            K, sets = max_pf_sets(n, edges)
            if len(sets) < 2 or len(sets) > 1000:
                continue
            dm = max((a & ~b).bit_count() for a in sets for b in sets)
            if dm == 0:
                continue
            nu = nu_true(n, edges)
            rows.append((dm, nu, n, edges))
        print("finished", n, "rows", len(rows), "elapsed", round(time.time() - t0, 1), flush=True)
    for C in (0, 1, 2, 3):
        bad = [z for z in rows if z[0] > z[1] + C]
        print("d > nu +", C, ":", len(bad))
        if bad:
            z = max(bad, key=lambda z: z[0] - z[1])
            print(" worst", z[:3], "edges", z[3])
    print("max d-nu", max((z[0] - z[1] for z in rows), default=None),
          "max d/nu", max((z[0] / max(z[1], 1) for z in rows), default=None))


if __name__ == "__main__":
    main()
