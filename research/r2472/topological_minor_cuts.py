# -*- coding: utf-8 -*-
"""Heuristic separation by low-weight K33 subdivisions."""
import heapq
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x
from research.r2472.lp_floor_extend import sample_er


def weighted_path(adj, w, src, dst, banned):
    dist = {src: 0.0}
    prev = {}
    pq = [(0.0, src)]
    while pq:
        d, v = heapq.heappop(pq)
        if d != dist.get(v):
            continue
        if v == dst:
            path = [v]
            while v in prev:
                v = prev[v]; path.append(v)
            return path[::-1]
        for u in adj[v]:
            if u in banned and u != dst:
                continue
            nd = d + (0.0 if u == src else float(w[u]))
            if nd < dist.get(u, float("inf")):
                dist[u] = nd; prev[u] = v
                heapq.heappush(pq, (nd, u))
    return None


def find_subdivision(adj, w, rng, trials=2000):
    n = len(adj)
    core = [v for v in range(n) if len(adj[v]) >= 2]
    core.sort(key=lambda v: w[v])
    pool = core[:min(60, len(core))]
    best = None
    for t in range(trials):
        if len(pool) < 6:
            break
        branch = rng.choice(pool, size=6, replace=False).tolist()
        left, right = branch[:3], branch[3:]
        bset = set(branch)
        used = set()
        paths = []
        pairs = [(a,b) for a in left for b in right]
        rng.shuffle(pairs)
        ok = True
        for a,b in pairs:
            path = weighted_path(adj,w,a,b,used | (bset-{a,b}))
            if path is None:
                ok = False; break
            internal = set(path[1:-1])
            if internal & used:
                ok = False; break
            used |= internal
            paths.append(path)
        if not ok:
            continue
        vertices = set(branch) | used
        weight = float(sum(w[v] for v in vertices))
        if best is None or weight < best[0]:
            best = (weight, sorted(vertices), paths)
            if weight < 1.5:
                break
    return best


def main():
    rng = np.random.default_rng(24734)
    n = 200
    edges = sample_er(n,3.0,rng); u,v = edges[:,0],edges[:,1]
    lp,x = ownership_x(n,u,v)
    w = 1-x
    adj = [[] for _ in range(n)]
    for a,b in edges:
        a=int(a); b=int(b); adj[a].append(b); adj[b].append(a)
    t0=time.time()
    best = find_subdivision(adj,w,rng,trials=5000)
    out = {"n":n,"lp":lp,"best_weight":None if best is None else best[0],
           "vertices":None if best is None else best[1],
           "paths":None if best is None else best[2],"sec":time.time()-t0}
    p=ROOT/"decycling_results/finiten/r2472_k33_subdivision_search.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__ == "__main__":
    main()
