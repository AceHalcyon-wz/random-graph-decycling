#!/usr/bin/env python
# -*- coding: utf-8 -*-
import multiprocessing as mp
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def fano_edges():
    lines = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5),
             (1, 4, 6), (2, 3, 6), (2, 4, 5)]
    edges = []
    for j, line in enumerate(lines):
        for i in line:
            edges.append((i, 7 + j))
    return 14, edges


def worker(q):
    from research.cert.r2307_delta_h import build, all_min_decycling, delta_h
    from research.r2466.true_cycle_packing import nu_true
    n, cross = fano_edges()
    edges = [(i, i + 1) for i in range(6)] + [(7 + i, 8 + i) for i in range(6)] + cross
    adj = build(n, edges)
    E0, sols, nodes, memo = all_min_decycling(adj, n, cap=20000)
    q.put((E0, len(sols), delta_h(sols), nu_true(n, edges), nodes))


if __name__ == "__main__":
    q = mp.Queue()
    p = mp.Process(target=worker, args=(q,))
    p.start(); p.join(60)
    if p.is_alive():
        p.terminate(); p.join(); print("TIMEOUT")
    else:
        print(q.get())
