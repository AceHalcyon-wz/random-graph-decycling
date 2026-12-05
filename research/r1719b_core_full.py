# -*- coding: utf-8 -*-
"""R1719-B: complete test of (GE*) and (DC*) on cubic cores (all triples, n <= 14).

Efficient scheme: one partition-pair enumeration per graph gives S for ALL
terminal triples at once (sweep_from_dist).  So for a graph U we enumerate
  U, and each U-e and U/e  (2m+1 graphs)
and then test, for every independent triple with S(U) < 0,
  (GE*)  exists usable e : S(U-e)  >= S(U)
  (DC*)  exists usable e : S(U-e) + S(U/e) >= S(U).
"""
from __future__ import annotations

import json
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid, sweep_from_dist  # noqa: E402
from r1717_delcon import contract  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def cubic(n, rng, extra=0):
    while True:
        stubs = []
        for v in range(n):
            stubs += [v] * 3
        rng.shuffle(stubs)
        seen, edges, ok = set(), [], True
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


def S_all(n, edges, triples):
    res = enumerate_valid(n, edges, want_masks=False, dedupe=True)
    if not res['dist']:
        return None
    S, _ = sweep_from_dist(n, triples, res['dist'])
    return S


def run(n, extra, rng):
    edges = cubic(n, rng, extra)
    triples = np.array([(g, a, b) for g in range(n) for a in range(g + 1, n)
                        for b in range(a + 1, n)], dtype=np.int64)
    S0 = S_all(n, edges, triples)
    if S0 is None:
        return None
    Sdel = []
    for k, e0 in enumerate(edges):
        ed = [f for j, f in enumerate(edges) if j != k]
        Sdel.append(S_all(n, ed, triples))
    Scon2 = []
    for k, e0 in enumerate(edges):
        x, y = min(e0), max(e0)
        mp = {}
        nxt = 0
        for w in range(n):
            if w == y:
                continue
            mp[w] = nxt
            nxt += 1
        mp[y] = mp[x]
        tri2 = np.array([[mp[int(t)] for t in t] for t in triples], dtype=np.int64)
        ok = np.array([len(set(t)) == 3 for t in tri2])
        ed = [f for j, f in enumerate(edges) if j != k]
        ec = [(mp[a], mp[b]) for (a, b) in ed]
        res = enumerate_valid(n - 1, ec, want_masks=False, dedupe=True)
        if not res['dist']:
            Scon2.append(None)
            continue
        Sc, _ = sweep_from_dist(n - 1, tri2[ok], res['dist'])
        full = np.full(len(triples), 10 ** 12, dtype=np.int64)
        full[ok] = Sc
        Scon2.append(full)
    adj = np.zeros((n, n), dtype=bool)
    for (u, v) in edges:
        adj[u, v] = adj[v, u] = True
    t = triples
    indep = (~adj[t[:, 0], t[:, 1]]) & (~adj[t[:, 0], t[:, 2]]) & (~adj[t[:, 1], t[:, 2]])
    idx = np.where(indep & (S0 < 0))[0]
    ge_fail, dc_fail = [], []
    for i in idx:
        Sv = int(S0[i])
        best_g = max(int(Sd[i]) for Sd in Sdel)
        best_d = max(int(Sd[i]) + int(Sc[i]) for Sd, Sc in zip(Sdel, Scon2) if Sc is not None)
        if best_g < Sv:
            ge_fail.append((tuple(int(x) for x in triples[i]), Sv, best_g))
        if best_d < Sv:
            dc_fail.append((tuple(int(x) for x in triples[i]), Sv, best_d))
    return dict(n=n, m=len(edges), extra=extra, ntriples=int(len(idx)),
                GE_fail=len(ge_fail), DC_fail=len(dc_fail),
                GE_ex=ge_fail[:3], DC_ex=dc_fail[:3],
                maxS=int(S0[indep].max()) if indep.any() else None)


def main():
    rng = random.Random(1719)
    rec = []
    for n, extra in ((8, 0), (10, 0), (12, 0), (14, 0), (14, 2)):
        r = run(n, extra, rng)
        print(r, flush=True)
        rec.append(r)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1719b_core_full.json'), 'w', encoding='utf-8') as f:
        json.dump(rec, f, indent=2, default=str)


if __name__ == '__main__':
    main()
