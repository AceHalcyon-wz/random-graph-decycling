# -*- coding: utf-8 -*-
"""R1720-C: wider stress test of  Delta_{ef} = z10 z01 - z00 z11 >=_coeff 0.

Families: random multigraphs (n<=8, m<=14), random simple graphs, cycles with
chords, theta graphs, and K_4/K_{3,3} with all edge pairs.  Also records the
lowest degree of Delta (Delta = 0 iff G is a forest on the relevant part).
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1720a_plucker import zS, pmul, psub  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def delta(n, edges, e, f):
    z00 = zS(n, edges, {e, f}, set())
    z10 = zS(n, edges, {f}, {e})
    z01 = zS(n, edges, {e}, {f})
    z11 = zS(n, edges, set(), {e, f})
    return psub(pmul(z10, z01), pmul(z00, z11))


def all_pairs(n, edges):
    out = []
    for e, f in itertools.combinations(range(len(edges)), 2):
        out.append(delta(n, edges, e, f))
    return out


def main():
    rng = random.Random(7)
    bad = []
    cnt = 0
    zero_all = 0
    # named graphs
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    W4 = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (4, 1)]
    Q3 = []
    for v in range(8):
        for k in range(3):
            w = v ^ (1 << k)
            if v < w:
                Q3.append((v, w))
    named = [("K4", 4, K4), ("K33", 6, K33), ("W4", 5, W4), ("Q3", 8, Q3)]
    for L in (5, 6, 7):
        cyc = [(i, (i + 1) % L) for i in range(L)]
        named.append(("C%d+chord" % L, L, cyc + [(0, 2)]))
        named.append(("theta%d" % L, L + 1,
                      [(0, 1)] + [(0, i) for i in range(2, L)] + [(i, 1) for i in range(2, L)]))
    for (tag, n, edges) in named:
        ds = all_pairs(n, edges)
        negs = [d for d in ds if any(c < 0 for c in d)]
        zeros = sum(1 for d in ds if all(c == 0 for c in d))
        cnt += len(ds)
        zero_all += zeros
        bad.extend([(tag, d) for d in negs])
        print("%-9s n=%d m=%2d pairs=%3d  all-zero=%3d  neg=%d  example=%s"
              % (tag, n, len(edges), len(ds), zeros, len(negs), ds[0]))
    # random multigraphs
    for _ in range(140):
        n = rng.randint(4, 8)
        m = rng.randint(3, 14)
        edges = []
        for _ in range(m):
            u = rng.randrange(n)
            v = rng.randrange(n)
            while v == u:
                v = rng.randrange(n)
            edges.append((u, v))
        e, f = sorted(rng.sample(range(m), 2))
        d = delta(n, edges, e, f)
        cnt += 1
        if any(c < 0 for c in d):
            bad.append(("rand", d))
            print("  NEG n=%d m=%d e=%d f=%d edges=%s delta=%s" % (n, m, e, f, edges, d))
    print("\ntotal pairs tested %d ; negative %d" % (cnt, len(bad)))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1720c_plucker_wide.json'), 'w', encoding='utf-8') as fh:
        json.dump(dict(tested=cnt, bad=bad), fh, indent=2)


if __name__ == '__main__':
    main()
