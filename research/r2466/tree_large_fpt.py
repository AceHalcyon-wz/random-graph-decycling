#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""FPT scan of two-tree cross family; no exhaustive 2^n for n>16."""
import multiprocessing as mp
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def worker(d, r, q):
    from research.cert.r2307_delta_h import build, all_min_decycling, delta_h
    from research.r2466.tree_bipartite_family import build as build_tree
    from research.r2466.true_cycle_packing import nu_true
    rng = random.Random(246616 + 100 * d + r)
    n, edges = build_tree(d, r, rng)
    adj = build(n, edges)
    t0 = time.time()
    E0, sols, nodes, memo = all_min_decycling(adj, n, cap=10000)
    dm = delta_h(sols)
    nu = nu_true(n, edges)
    q.put((d, r, E0, len(sols), dm, nu, nodes, round(time.time() - t0, 2)))


def main():
    for d, r in ((9, 3), (9, 4), (10, 3)):
        q = mp.Queue()
        p = mp.Process(target=worker, args=(d, r, q))
        p.start()
        p.join(45)
        if p.is_alive():
            p.terminate(); p.join()
            print("d", d, "r", r, "TIMEOUT", flush=True)
        else:
            print(q.get(), flush=True)


if __name__ == "__main__":
    mp.freeze_support()
    main()
