#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Hunt d=5 optimum pair with nu<=2 in two-tree cross graphs."""
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import max_pf_sets, pf_mask  # noqa: E402
from research.r2466.true_cycle_packing import nu_true  # noqa: E402


def main():
    rng = random.Random(246618)
    d = 5
    n = 10
    S = (1 << d) - 1
    T = S << d
    full = (1 << n) - 1
    tested = 0
    optimal = 0
    for it in range(3000):
        edges = []
        # random forest inside each side: random recursive tree or path/star mix
        for base in (0, d):
            mode = rng.random()
            if mode < 0.5:
                edges += [(base + i, base + i + 1) for i in range(d - 1)]
            elif mode < 0.8:
                edges += [(base, base + i) for i in range(1, d)]
            else:
                for v in range(1, d):
                    edges.append((base + rng.randrange(v), base + v))
        p = rng.choice((0.25, 0.35, 0.5, 0.7, 0.9))
        for i in range(d):
            for j in range(d):
                if rng.random() < p:
                    edges.append((i, d + j))
        edges = sorted(set(edges))
        tested += 1
        # quick necessary condition: no 6-set pf, and S,T pf by construction
        K, sets = max_pf_sets(n, edges)
        if K != d:
            continue
        Bs = [full ^ A for A in sets]
        if S not in Bs or T not in Bs:
            continue
        optimal += 1
        nu = nu_true(n, edges)
        if nu <= 2:
            dm = max((B & ~Bp).bit_count() for B in Bs for Bp in Bs)
            print("FOUND nu", nu, "dmax", dm, "nsol", len(sets), "edges", edges, flush=True)
            if dm > 2 * nu:
                print("COUNTEREXAMPLE d>2nu", flush=True)
                return
        if it % 200 == 0:
            print("it", it, "optimal", optimal, flush=True)
    print("done tested", tested, "optimal", optimal)


if __name__ == "__main__":
    main()
