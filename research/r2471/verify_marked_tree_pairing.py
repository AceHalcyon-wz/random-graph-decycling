# -*- coding: utf-8 -*-
"""Exact gate for the marked-block tree pairing tax."""
import itertools
import json
import sys
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def min_deletions(T, marked):
    best = len(marked)
    verts = list(T.nodes())
    for mask in range(1 << len(verts)):
        k = mask.bit_count()
        if k >= best:
            continue
        H = T.copy(); H.remove_nodes_from([v for i, v in enumerate(verts) if mask >> i & 1])
        ok = all(len(set(comp) & marked) <= 1 for comp in nx.connected_components(H))
        if ok:
            best = k
    return best


def main():
    checked = 0
    failures = []
    for n in range(2, 7):
        verts = list(range(n))
        for seq in itertools.product(range(n), repeat=n - 2):
            T = nx.Graph(); T.add_nodes_from(verts)
            deg = [1] * n
            for v in seq:
                deg[v] += 1
            for v in seq:
                leaf = next(i for i in range(n) if deg[i] == 1)
                T.add_edge(leaf, v); deg[leaf] -= 1; deg[v] -= 1
            rem = [i for i in range(n) if deg[i] == 1]
            T.add_edge(rem[0], rem[1])
            for mm in range(1, 1 << n):
                marked = {i for i in range(n) if mm >> i & 1}
                b = len(marked)
                md = min_deletions(T, marked)
                checked += 1
                if md > b // 2:
                    failures.append({"n": n, "edges": list(T.edges()),
                                     "marked": sorted(marked), "min_deletions": md,
                                     "bound": b // 2})
                    break
            if failures:
                break
        if failures:
            break
    out = {"checked": checked, "failures": failures}
    p = ROOT / "decycling_results/finiten/r2471_marked_tree_pairing_gate.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)
    assert not failures


if __name__ == "__main__":
    main()
