# -*- coding: utf-8 -*-
"""R1719-A: do (GE*) / (DC*) survive in the TRUE residual (core, m = 1.5n)?

R1717-E found that the only failures of (GE)/(DC) sit at S(U)=0 and that both
hold on all 278 tested instances.  But those instances were mostly non-cores,
where the non-terminal-leaf law  S(U) = 2 S(U-e)  makes (GE*) automatic.
Here we test on cubic graphs (non-terminal min degree 3, terminals pairwise
non-adjacent, m = 1.5 n), i.e. squarely inside 2 <= r <= n-4, where every
vertex has degree 3 and no leaf law applies.

For each independent terminal triple with S(U) < 0 we ask:
  (GE*)  exists usable edge e with  S(U) <= S(U-e)
  (DC*)  exists usable edge e with  S(U) <= S(U-e) + S(U/e)
"usable" = at most one terminal endpoint.
"""
from __future__ import annotations

import json
import os
import random
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid, sweep_from_dist  # noqa: E402
from r1717_sigma import S_of  # noqa: E402
from r1717_delcon import contract  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def cubic(n, rng):
    while True:
        stubs = []
        for v in range(n):
            stubs += [v] * 3
        rng.shuffle(stubs)
        seen = set()
        edges = []
        ok = True
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v or (min(u, v), max(u, v)) in seen:
                ok = False
                break
            seen.add((min(u, v), max(u, v)))
            edges.append((u, v))
        if ok:
            return edges


def main():
    rng = random.Random(1719)
    rec = []
    for n in (8, 10, 12):
        edges = cubic(n, rng)
        triples = np.array([(g, a, b) for g in range(n) for a in range(g + 1, n)
                            for b in range(a + 1, n)], dtype=np.int64)
        res = enumerate_valid(n, edges, want_masks=False, dedupe=True)
        S, _ = sweep_from_dist(n, triples, res['dist'])
        adj = np.zeros((n, n), dtype=bool)
        for (u, v) in edges:
            adj[u, v] = adj[v, u] = True
        keep = [(~adj[t[0], t[1]]) & (~adj[t[0], t[2]]) & (~adj[t[1], t[2]])
                for t in triples]
        keep = np.array(keep)
        idx = np.where(keep & (S < 0))[0]
        ge_ok = dc_ok = 0
        ge_fail = []
        for i in idx:
            tri = tuple(int(x) for x in triples[i])
            Sv = int(S[i])
            okg = okd = False
            best = None
            for k, e0 in enumerate(edges):
                if len(set(e0) & set(tri)) > 1:
                    continue
                ed = [f for j, f in enumerate(edges) if j != k]
                Sdel = S_of(n, ed, tri)
                if best is None or Sdel > best:
                    best = Sdel
                if Sdel >= Sv:
                    okg = True
                nc, ec, tc = contract(n, edges, e0, tri, k)
                if Sdel + S_of(nc, ec, tc) >= Sv:
                    okd = True
                if okg and okd:
                    break
            ge_ok += okg
            dc_ok += okd
            if not okg:
                ge_fail.append((tri, Sv, best))
        r = dict(n=n, m=len(edges), ntriples_neg=int(len(idx)),
                 GE_ok=int(ge_ok), DC_ok=int(dc_ok), GE_fail=len(ge_fail),
                 examples=ge_fail[:4])
        print(r, flush=True)
        rec.append(r)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1719a_core_ge_dc.json'), 'w', encoding='utf-8') as f:
        json.dump(rec, f, indent=2, default=str)


if __name__ == '__main__':
    main()
