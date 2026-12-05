# -*- coding: utf-8 -*-
"""R1718-A: counterexample hunt for (CS) in the residual regime (n = 10, 12, 14)."""
from __future__ import annotations

import json
import os
import random
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid, sweep_from_dist  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def cubic(n, rng, extra=0):
    while True:
        stubs = []
        for v in range(n):
            stubs += [v] * 3
        rng.shuffle(stubs)
        ok = True
        seen = set()
        edges = []
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v or (min(u, v), max(u, v)) in seen:
                ok = False
                break
            seen.add((min(u, v), max(u, v)))
            edges.append((u, v))
        if ok:
            break
    for _ in range(extra):
        for _t in range(300):
            u = rng.randrange(n)
            v = rng.randrange(n)
            if u != v and (min(u, v), max(u, v)) not in seen:
                seen.add((min(u, v), max(u, v)))
                edges.append((u, v))
                break
    return edges


def main():
    rng = random.Random(20261027)
    rec = []
    for n in (16, 18):
        triples = np.array([(g, a, b) for g in range(n) for a in range(g + 1, n)
                            for b in range(a + 1, n)], dtype=np.int64)
        for trial in range(1):
            edges = cubic(n, rng)
            t0 = time.time()
            res = enumerate_valid(n, edges, want_masks=False, dedupe=True)
            t1 = time.time()
            if not res['dist']:
                print('n=%d trial=%d empty' % (n, trial), flush=True)
                continue
            S, _ = sweep_from_dist(n, triples, res['dist'])
            adj = np.zeros((n, n), dtype=bool)
            for (u, v) in edges:
                adj[u, v] = adj[v, u] = True
            g_, a_, b_ = triples[:, 0], triples[:, 1], triples[:, 2]
            keep = (~adj[g_, a_]) & (~adj[g_, b_]) & (~adj[a_, b_])
            sub = S[keep]
            r = dict(n=n, m=len(edges), trial=trial, nstates=len(res['dist']),
                     nvalid=res['nvalid'], ntriples=int(keep.sum()),
                     maxS=int(sub.max()), npos=int((sub > 0).sum()),
                     nzero=int((sub == 0).sum()), nneg=int((sub < 0).sum()),
                     enum_s=round(t1 - t0, 2))
            print(r, flush=True)
            rec.append(r)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1718a_cs_hunt_big.json'), 'w', encoding='utf-8') as f:
        json.dump(rec, f, indent=2)


if __name__ == '__main__':
    main()
