#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Count unicyclic components on both sides of optimal deletion-set pairs."""
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import max_pf_sets  # noqa: E402
from research.r2466.true_cycle_packing import nu_true  # noqa: E402


def component_stats(n, edges, mask):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        if mask >> a & 1 and mask >> b & 1:
            adj[a].append(b); adj[b].append(a)
    seen = 0
    trees = unis = 0
    sizes = []
    for s in range(n):
        if not (mask >> s & 1) or seen >> s & 1:
            continue
        stack = [s]; seen |= 1 << s
        verts = []
        ee = 0
        while stack:
            x = stack.pop(); verts.append(x)
            ee += len(adj[x])
            for y in adj[x]:
                if not (seen >> y & 1):
                    seen |= 1 << y; stack.append(y)
        ee //= 2
        if ee == len(verts) - 1:
            trees += 1
        elif ee == len(verts):
            unis += 1
        else:
            raise AssertionError("not pf")
        sizes.append(len(verts))
    return trees, unis, max(sizes)


def main():
    rng = random.Random(246619)
    rows = []
    for n in range(8, 14):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for it in range(80):
            c = rng.choice((3, 4, 6))
            edges = [e for e in pairs if rng.random() < c / n]
            K, sets = max_pf_sets(n, edges)
            if len(sets) < 2 or len(sets) > 500:
                continue
            full = (1 << n) - 1
            Bs = [full ^ A for A in sets]
            B, Bp = max(((B, Bp) for i, B in enumerate(Bs) for Bp in Bs[i + 1:]),
                        key=lambda z: (z[0] & z[1]).bit_count(), default=(None, None))
            if B is None:
                continue
            S = B & ~Bp; T = Bp & ~B
            d = S.bit_count()
            if not d:
                continue
            H = full ^ (B & Bp)
            ts, us, ms = component_stats(n, edges, H ^ S)
            tt, ut, mt = component_stats(n, edges, H ^ T)
            nu = nu_true(n, edges)
            rows.append((d, nu, us, ut, ts, tt, ms, mt, n, edges, B, Bp))
    print("cases", len(rows))
    print("d>2max(u)", sum(1 for z in rows if z[0] > 2 * max(z[2], z[3])))
    print("d>2(uS+uT)", sum(1 for z in rows if z[0] > 2 * (z[2] + z[3])))
    for z in sorted(rows, key=lambda z: z[0] / max(1, z[2] + z[3]), reverse=True)[:10]:
        print("d,nu,uS,uT,tS,tT,maxsizeS,T,n", z[:9])
    # known d7 example
    E = [(0, 1), (0, 7), (0, 8), (0, 9), (0, 12), (1, 2), (1, 8), (1, 10), (1, 12), (1, 13), (2, 3), (2, 7), (2, 8), (2, 10), (2, 13), (3, 4), (3, 8), (3, 10), (3, 11), (3, 12), (3, 13), (4, 5), (4, 8), (4, 9), (4, 10), (4, 11), (4, 12), (5, 6), (5, 7), (5, 9), (5, 10), (5, 11), (6, 7), (6, 8), (6, 11), (6, 13), (7, 8), (8, 9), (9, 10), (10, 11), (11, 12), (12, 13)]
    n = 14; K, sets = max_pf_sets(n, E); full = (1 << n) - 1; Bs = [full ^ A for A in sets]
    B, Bp = max(((B, Bp) for i, B in enumerate(Bs) for Bp in Bs[i + 1:]), key=lambda z: (z[0] & z[1]).bit_count())
    S = B & ~Bp; T = Bp & ~B; H = full ^ (B & Bp)
    print("known d7", component_stats(n, E, H ^ S), component_stats(n, E, H ^ T),
          "S,T", S.bit_count(), T.bit_count(), "nu", nu_true(n, E))


if __name__ == "__main__":
    main()
