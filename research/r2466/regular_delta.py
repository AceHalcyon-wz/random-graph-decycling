#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Exact Hamming diameter of minimum pseudoforest deletion sets on cubic graphs."""
import multiprocessing as mp
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def one(n, seed, q):
    import networkx as nx
    from research.cert.r2307_delta_h import build, all_min_decycling, delta_h
    G = nx.random_regular_graph(3, n, seed=246600 + seed + n * 100)
    edges = list(G.edges())
    adj = build(n, edges)
    t0 = time.time()
    E0, sols, nodes, memo = all_min_decycling(adj, n, cap=30000)
    q.put((n, seed, E0, len(sols), delta_h(sols), nodes, round(time.time() - t0, 2)))


def main():
    for n in (12, 16, 20, 24):
        for seed in (1, 2):
            q = mp.Queue()
            p = mp.Process(target=one, args=(n, seed, q))
            p.start(); p.join(60)
            if p.is_alive():
                p.terminate(); p.join(); print(n, seed, "TIMEOUT", flush=True)
            else:
                print(q.get(), flush=True)


if __name__ == "__main__":
    mp.freeze_support()
    main()
