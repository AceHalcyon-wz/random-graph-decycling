# -*- coding: utf-8 -*-
"""R1518s 基准：测 n=8..12、m 到 2n-4 的随机（多重）图上 E1/E3 的规模与耗时。

跑法：python research/r1518s_bench.py
"""
from __future__ import annotations

import random
import time

import numpy as np

from r1518s_engine import E1_instance, E3_instance, all_triples


def rand_edges(n, m, rng, multi=False):
    if multi:
        out = []
        for _ in range(m):
            u = rng.randrange(n)
            v = rng.randrange(n - 1)
            if v >= u:
                v += 1
            out.append((u, v))
        return out
    pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
    return rng.sample(pairs, m)


def bench():
    rng = random.Random(20251023)
    print("n  m   nvalid   nstates   nodes     t_E1(s)  t_E3(s)  S_max  S_min  D_min")
    for n in (8, 9, 10, 11, 12):
        for m in {n, n + 2, 2 * n - 5, 2 * n - 4}:
            if m > 2 * n - 4 or m < 1:
                continue
            for trial in range(2):
                edges = rand_edges(n, m, rng, multi=(trial == 1))
                tri = all_triples(n)
                t0 = time.time()
                r1 = E1_instance(n, edges, tri)
                t1 = time.time()
                try:
                    r3 = E3_instance(n, edges, tri)
                    ok = np.array_equal(r1["S"], r3["S"])
                    t2 = time.time()
                    e3 = "%.2f" % (t2 - t1)
                    sat = "same" if ok else "DIFF"
                except Exception as exc:  # pragma: no cover
                    e3 = "ERR"
                    sat = str(exc)[:20]
                print("%2d %2d %8d %8d %9d %8.2f %8s %5d %5d %5d %s" % (
                    n, m, r1["nvalid"], r1["nstates"], r1["nodes"], t1 - t0,
                    e3, int(r1["S"].max()), int(r1["S"].min()), 0, sat))


if __name__ == "__main__":
    bench()