#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Split e = #u~v~w by whether the unique u-w path passes through v."""
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2465.tau_engine import _uf_comp, _cls_from_comp  # noqa: E402


def classify(nv, edges, terms):
    u, v, w = terms
    m = len(edges)
    out = {"e_v": 0, "e_notv": 0, "c": 0, "n": 0, "a": 0, "b": 0}
    examples = []
    for mask in range(1 << m):
        F = [edges[i] for i in range(m) if mask >> i & 1]
        par = list(range(nv))
        ok = True
        for a, b in F:
            ra, rb = a, b
            while par[ra] != ra:
                ra = par[ra]
            while par[rb] != rb:
                rb = par[rb]
            if ra == rb:
                ok = False; break
            par[ra] = rb
        if not ok:
            continue
        comp = _uf_comp(nv, F)
        cl = _cls_from_comp(comp, u, v, w)
        if cl != "e":
            if cl in out:
                out[cl] += 1
            continue
        # path from u to w in F, test whether v lies on it by removing v and seeing separation
        # Build adjacency and BFS parent to recover path.
        adj = [[] for _ in range(nv)]
        for a, b in F:
            adj[a].append(b); adj[b].append(a)
        parent = {u: -1}
        stack = [u]
        while stack and w not in parent:
            x = stack.pop()
            for y in adj[x]:
                if y not in parent:
                    parent[y] = x; stack.append(y)
        path = set()
        x = w
        while x != -1:
            path.add(x); x = parent[x]
        if v in path:
            out["e_v"] += 1
        else:
            out["e_notv"] += 1
            if len(examples) < 3:
                examples.append(F)
    return out, examples


def main():
    cases = [("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)], (0, 1, 2)),
             ("K3", 3, [(0, 1), (1, 2), (0, 2)], (0, 1, 2))]
    rng = random.Random(246620)
    for name, n, E, terms in cases:
        out, ex = classify(n, E, terms)
        print(name, out)
    for it in range(12):
        n = 6
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        E = rng.sample(pairs, rng.randint(6, 9))
        out, ex = classify(n, E, (0, 1, 2))
        if out["e_v"] or out["e_notv"]:
            print("random", it, out)
            if out["e_notv"]:
                print(" example notv", ex[0])


if __name__ == "__main__":
    main()
