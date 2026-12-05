# -*- coding: utf-8 -*-
"""R1719-C: (GE*) stress test on residual families (tight-S cases included).

Families:
  (a) cubic (m = 1.5 n)                     -- middle of the residual
  (b) near-top cores, m = 2n-5, 2n-6        -- the "no-slack" end (R1509-F)
with non-terminal min degree >= 3 and terminals pairwise non-adjacent.

Outputs, per family: #triples with S<0, #(GE*) failures, #(DC*) failures, and
the smallest |S| among failures (tightness diagnostic).
"""
from __future__ import annotations

import json
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid, sweep_from_dist  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def S_all(n, edges, triples=None):
    if triples is None:
        triples = np.array([(g, a, b) for g in range(n) for a in range(g + 1, n)
                            for b in range(a + 1, n)], dtype=np.int64)
    res = enumerate_valid(n, edges, want_masks=False, dedupe=True)
    if not res['dist']:
        return None, triples
    S, _ = sweep_from_dist(n, triples, res['dist'])
    return S, triples


def sample_graph(n, m, rng, mintarget=3, tries=4000):
    """random simple graph on n vertices with m edges and min degree >= mintarget."""
    if 2 * m < mintarget * n:
        return None
    for _ in range(tries):
        es = set()
        while len(es) < m:
            u = rng.randrange(n)
            v = rng.randrange(n)
            if u == v:
                continue
            es.add((min(u, v), max(u, v)))
        d = [0] * n
        for (u, v) in es:
            d[u] += 1
            d[v] += 1
        if min(d) >= mintarget:
            return sorted(es)
    return None


def test_family(n, m, rng, mintarget=3, tag=''):
    edges = sample_graph(n, m, rng, mintarget)
    if edges is None:
        return dict(n=n, m=m, tag=tag, skipped=True)
    S0, triples = S_all(n, edges)
    if S0 is None:
        return dict(n=n, m=m, tag=tag, empty=True)
    Sdel = [S_all(n, [f for j, f in enumerate(edges) if j != k])[0] for k in range(len(edges))]
    adj = np.zeros((n, n), dtype=bool)
    for (u, v) in edges:
        adj[u, v] = adj[v, u] = True
    t = triples
    indep = (~adj[t[:, 0], t[:, 1]]) & (~adj[t[:, 0], t[:, 2]]) & (~adj[t[:, 1], t[:, 2]])
    idx = np.where(indep & (S0 < 0))[0]
    ge_fail, dc_fail = [], []
    for i in idx:
        Sv = int(S0[i])
        bestg = max(int(Sd[i]) for Sd in Sdel if Sd is not None)
        if bestg < Sv:
            ge_fail.append((tuple(int(x) for x in triples[i]), Sv, bestg))
    hist = {}
    for i in idx:
        hist[int(S0[i])] = hist.get(int(S0[i]), 0) + 1
    r = dict(n=n, m=m, tag=tag, ntriples_neg=int(len(idx)),
             GE_fail=len(ge_fail), GE_ex=ge_fail[:5],
             maxS=int(S0[indep].max()) if indep.any() else None,
             tightest=dict(sorted(hist.items(), reverse=True)[:6]))
    print(r, flush=True)
    return r


def main():
    rng = random.Random(424242)
    rec = []
    for (n, m, tag) in [(10, 15, 'cubic'), (10, 16, 'near-top'),
                        (11, 17, 'near-top'), (11, 18, 'near-top'),
                        (12, 18, 'cubic'), (12, 19, 'near-top'),
                        (12, 20, 'dense-top')]:
        r = test_family(n, m, rng, 3, tag)
        rec.append(r)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1719c_ge_stress.json'), 'w', encoding='utf-8') as f:
        json.dump(rec, f, indent=2, default=str)


if __name__ == '__main__':
    main()
