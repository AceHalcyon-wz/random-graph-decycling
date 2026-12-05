# -*- coding: utf-8 -*-
"""R1717-C: (i) is max_e S(U+e) always 0?  (ii) weighted non-edge averages.

If some weight w>0 on every non-edge satisfies  sum_e w_e [S(U+e)-S(U)] >= 0,
then some single e has S(U+e) >= S(U) (climbing lemma GAP-61).
"""
from __future__ import annotations

import os
import random
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid  # noqa: E402
from r1717_sigma import S_of, nonedges  # noqa: E402


def deg(n, edges):
    d = [0] * n
    for u, v in edges:
        d[u] += 1
        d[v] += 1
    return d


def cn(n, edges, x, y):
    """# of common neighbours (multigraph-aware: product of multiplicities)."""
    nb = {}
    for u, v in edges:
        nb.setdefault(u, Counter())[v] += 1
        nb.setdefault(v, Counter())[u] += 1
    cx = nb.get(x, Counter())
    cy = nb.get(y, Counter())
    return sum(cx[k] * cy[k] for k in cx if k in cy)


WEIGHTS = {
    'uniform':      lambda n, e, d, x, y: 1,
    'degprod':      lambda n, e, d, x, y: d[x] * d[y],
    'degsum':       lambda n, e, d, x, y: d[x] + d[y],
    'degmax':       lambda n, e, d, x, y: max(d[x], d[y]),
    'cn_plus1':     lambda n, e, d, x, y: cn(n, e, x, y) + 1,
    'cn_sq':        lambda n, e, d, x, y: (cn(n, e, x, y) + 1) ** 2,
    'inv_degprod':  lambda n, e, d, x, y: 1.0 / (1 + d[x]) / (1 + d[y]),
    'negsq':        lambda n, e, d, x, y: 1.0 / (1 + (d[x] - d[y]) ** 2),
    'pow2deg':      lambda n, e, d, x, y: 2.0 ** (d[x] + d[y]),
    'lowdeg':       lambda n, e, d, x, y: 1.0 if d[x] <= 2 and d[y] <= 2 else 0.0,
}


def main():
    random.seed(9)
    stats = {k: 0 for k in WEIGHTS}
    nrow = 0
    zero_max_fail = []
    for _ in range(400):
        n = random.randint(4, 7)
        tri = tuple(random.sample(range(n), 3))
        m = random.randint(0, min(2 * n - 5, 10))
        edges = []
        for _ in range(m):
            u = random.randrange(n)
            v = random.randrange(n)
            while v == u:
                v = random.randrange(n)
            edges.append((u, v))
        S0 = S_of(n, edges, tri)
        NE = nonedges(n, edges)
        if not NE:
            continue
        d = deg(n, edges)
        diffs = {e: S_of(n, edges + [e], tri) - S0 for e in NE}
        nrow += 1
        mx = max(S0 + diffs[e] for e in NE)
        if mx != 0:
            zero_max_fail.append((n, m, tri, edges, S0, mx))
        for name, f in WEIGHTS.items():
            tot = sum(f(n, edges, d, x, y) * diffs[(x, y)] for (x, y) in NE)
            if tot < -1e-12:
                stats[name] += 1
    print("rows:", nrow)
    print("max_e S(U+e) != 0 :  %d" % len(zero_max_fail))
    for r in zero_max_fail[:6]:
        print("   n=%d m=%d tri=%s S=%d max=%d edges=%s" % (r[0], r[1], r[2], r[4], r[5], r[3]))
    print("\nweighted-average failures (sum_e w_e [S(U+e)-S(U)] < 0):")
    for name in WEIGHTS:
        print("   %-12s  %4d / %d" % (name, stats[name], nrow))


if __name__ == '__main__':
    main()
