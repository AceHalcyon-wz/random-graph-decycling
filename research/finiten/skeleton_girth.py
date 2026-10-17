# -*- coding: utf-8 -*-
"""L3 skeleton-Moore validation: shortest cycle in the branching skeleton.

Framework (Macris-Vuffray tropical, R305): the min-sum gap is charged to
"overloaded vertices" delta(F) = #{v : deg_F(v)=2, deg_G(v)>=3}.  Under the
phase-freedom premise (L1.5), gap <= min delta(C) over non-trivial cycles C.

L3 (skeleton-Moore bound, R586): any graph with min degree >=2 contains a
cycle with at most 2 log_2 |B| + 3 branching vertices (deg_G >= 3), where B is
the set of branching vertices.  Proof: suppress degree-2 vertices -> skeleton
multigraph H on B with min degree >=3; Moore bound gives girth(H) <= 2 log_2|B|+3.

This script measures, for ER(c=3) 2-cores:
  - |B| = # branching vertices (deg>=3 in the 2-core),
  - girth(H) = length of the shortest cycle in the branching skeleton
      (= the minimum # branching vertices on any cycle of G),
  - compares girth(H) against 2 log_2 |B| (the L3 prediction).

CORRECTNESS NOTE (R587 fix of R586): the skeleton must be built by processing
each core edge exactly ONCE (undirected); the first version processed each
endpoint independently and double-counted every skeleton edge, which produced a
spurious girth=2 (every edge appeared twice -> parallel edges -> 2-cycle).

Scaling question: is girth(H) O(1) (even stronger, supports conj:gapone) or
O(log n) (the Moore-bound rate)?  Either is o(n), validating L3.

Output JSON: decycling_results/finiten/skeleton_girth.json
"""
import sys
import os
import json
import math
from collections import defaultdict, deque

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from decycling.graphthy import graphs as gph  # noqa: E402

C = 3.0
SIZES = [100, 200, 400, 800]
N_INST = 20
SEED0 = 20260907


def trace_path_to_branch(start, first_nb, adj, deg_core):
    """From branching vertex `start` through degree-2 vertex `first_nb`, walk
    along degree-2 vertices to the next branching vertex.  Returns that
    branching vertex, or None if the path cycles back to `start` (a cycle with
    exactly 1 branching vertex = a skeleton loop)."""
    prev = start
    cur = first_nb
    while deg_core[cur] == 2:
        nbs = adj[cur]
        nxt = nbs[0] if nbs[1] == prev else nbs[1]
        prev, cur = cur, nxt
        if cur == start:
            return None
    return cur


def skeleton_girth(adj, deg_core, alive_ids):
    """Build skeleton multigraph H on branching vertices correctly (each core
    edge processed once). Returns (girth_H, |B|): girth_H = min # branching
    vertices on any cycle of G (0 = pure all-degree-2 cycle, 1 = loop,
    2 = parallel edges, ...)."""
    branch = [v for v in alive_ids if deg_core[v] >= 3]
    B = len(branch)
    bid = {v: i for i, v in enumerate(branch)}
    H = [[] for _ in range(B)]

    loop = False  # cycle with exactly 1 branching vertex

    # Pure all-degree-2 CYCLE detection (a cycle with 0 branching vertices).
    # Distinguish a cycle from a path: in a cycle every vertex has BOTH core
    # neighbors of degree 2; in a path the two endpoints have one branching
    # neighbor (so sum of degree-2 neighbors == 1, not 2).
    seen = set()
    for v in alive_ids:
        if v in seen or deg_core[v] != 2:
            continue
        comp = [v]
        seen.add(v)
        stack = [v]
        while stack:
            x = stack.pop()
            for nb in adj[x]:
                if nb not in seen and deg_core[nb] == 2:
                    seen.add(nb)
                    comp.append(nb)
                    stack.append(nb)
        if len(comp) >= 3 and all(
            sum(1 for nb in adj[x] if deg_core[nb] == 2) == 2 for x in comp
        ):
            return 0, B  # pure cycle, 0 branching vertices

    # Process each core edge exactly once (undirected)
    for v in alive_ids:
        for w in adj[v]:
            if w < v:
                continue  # process each undirected edge once
            dv, dw = deg_core[v], deg_core[w]
            if dv >= 3 and dw >= 3:
                # direct branch-branch edge
                H[bid[v]].append(bid[w])
                H[bid[w]].append(bid[v])
            elif dv >= 3 and dw == 2:
                end = trace_path_to_branch(v, w, adj, deg_core)
                if end is None:
                    loop = True
                else:
                    H[bid[v]].append(bid[end])
                    H[bid[end]].append(bid[v])
            elif dv == 2 and dw >= 3:
                end = trace_path_to_branch(w, v, adj, deg_core)
                if end is None:
                    loop = True
                else:
                    H[bid[w]].append(bid[end])
                    H[bid[end]].append(bid[w])
            # both degree-2: internal path edge or pure-cycle component (handled above)

    if loop:
        return 1, B

    # parallel edges -> girth 2.  Each undirected skeleton edge {u,w} contributes
    # exactly one w to H[u] (and one u to H[w]); a GENUINE parallel edge
    # (two degree-2 paths between u,w) contributes w to H[u] at least twice.
    for u in range(B):
        cnt = defaultdict(int)
        for w in H[u]:
            if w == u:
                return 1, B
            cnt[w] += 1
            if cnt[w] >= 2:
                return 2, B

    # BFS girth for simple graph
    girth = None
    for s in range(B):
        dist = [-1] * B
        par = [-1] * B
        dist[s] = 0
        dq = deque([s])
        while dq:
            u = dq.popleft()
            for w in H[u]:
                if dist[w] == -1:
                    dist[w] = dist[u] + 1
                    par[w] = u
                    dq.append(w)
                elif w != par[u]:
                    cyc = dist[u] + dist[w] + 1
                    if girth is None or cyc < girth:
                        girth = cyc
    return (girth if girth is not None else -1), B


def girth_G(adj, alive_ids):
    """Ordinary shortest cycle length in the 2-core (simple graph, girth>=3)."""
    best = None
    for s in alive_ids:
        dist = {s: 0}
        par = {s: -1}
        dq = deque([s])
        while dq:
            u = dq.popleft()
            for w in adj[u]:
                if w not in dist:
                    dist[w] = dist[u] + 1
                    par[w] = u
                    dq.append(w)
                elif w != par.get(u, -1):
                    cyc = dist[u] + dist[w] + 1
                    if best is None or cyc < best:
                        best = cyc
    return best if best is not None else -1


def main():
    rng = np.random.default_rng(SEED0)
    per_n = {}
    for n in SIZES:
        gh = []
        gg = []
        bs = []
        for _ in range(N_INST):
            ei, ej = gph.sample_er_edges(n, C, rng)
            alive, _, _, _, deg_core = gph.two_core_np(n, ei, ej)
            cei, cej = ei[alive[ei] & alive[ej]], ej[alive[ei] & alive[ej]]
            adj = defaultdict(list)
            for a, b in zip(cei.tolist(), cej.tolist()):
                adj[a].append(b)
                adj[b].append(a)
            alive_ids = [v for v in range(n) if alive[v]]
            gh_val, B = skeleton_girth(adj, deg_core, alive_ids)
            gg_val = girth_G(adj, alive_ids)
            gh.append(gh_val)
            gg.append(gg_val)
            bs.append(B)
        ghs = [x for x in gh if x >= 0]
        ggs = [x for x in gg if x >= 0]
        per_n[str(n)] = {
            "girth_H_mean": float(np.mean(ghs)),
            "girth_H_min": int(min(ghs)),
            "girth_H_max": int(max(ghs)),
            "girth_G_mean": float(np.mean(ggs)),
            "girth_G_min": int(min(ggs)),
            "B_mean": float(np.mean(bs)),
            "two_log2B": 2 * math.log2(float(np.mean(bs))) + 3,
            "n_inst": N_INST,
        }
        print(f"n={n}: girth_H={per_n[str(n)]['girth_H_mean']:.2f} "
              f"(min {per_n[str(n)]['girth_H_min']}, max {per_n[str(n)]['girth_H_max']}) "
              f"girth_G={per_n[str(n)]['girth_G_mean']:.2f} "
              f"|B|={per_n[str(n)]['B_mean']:.1f} "
              f"2log2|B|+3={per_n[str(n)]['two_log2B']:.1f}")

    out = {
        "meta": {
            "task": "L3 skeleton-Moore validation: shortest cycle in branching skeleton",
            "framework": "Macris-Vuffray tropical (R305): gap <= min delta(C) under "
                         "phase freedom; L3 Moore bound: girth(skeleton) <= 2log2|B|+3",
            "fix_note": "R587: skeleton built by processing each core edge once "
                        "(R586 double-counted edges -> spurious girth=2)",
            "c": C, "n_sizes": SIZES, "n_instances_per_size": N_INST, "seed": SEED0,
            "date": "2026-09-07",
        },
        "per_n": per_n,
    }
    out_dir = os.path.join(ROOT, "decycling_results", "finiten")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "skeleton_girth.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    print("wrote", out_path)


if __name__ == "__main__":
    main()
