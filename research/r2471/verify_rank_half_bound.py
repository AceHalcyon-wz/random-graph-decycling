# -*- coding: utf-8 -*-
"""Exact gate for E0(G) <= sum_C floor(r(C)/2)."""
import json
import math
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast


def rank_half_bound(G):
    by_component = 0
    total_rank = 0
    for comp in nx.connected_components(G):
        H = G.subgraph(comp)
        r = H.number_of_edges() - H.number_of_nodes() + 1
        by_component += r // 2
        total_rank += r
    return by_component, total_rank // 2


def main():
    rng = np.random.default_rng(24714)
    checked = 0
    failures = []
    # Exhaustive connected simple graphs through six vertices.
    for n in range(2, 7):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for em in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if em >> i & 1]
            G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
            if not nx.is_connected(G):
                continue
            e0 = e0_fast(n, edges)
            b1, b2 = rank_half_bound(G)
            checked += 1
            if e0 > b1 or e0 > b2:
                failures.append({"n": n, "edges": edges, "e0": e0, "b1": b1, "b2": b2})
                break
        if failures:
            break
    # Random exact connected graphs through twelve vertices.
    if not failures:
        for n in (7, 8, 9, 10, 12):
            for rep in range(200):
                G = nx.gnp_random_graph(n, float(rng.uniform(0.2, 0.9)),
                                        seed=int(rng.integers(1 << 30)))
                if not nx.is_connected(G):
                    continue
                edges = list(G.edges())
                e0 = e0_fast(n, edges)
                b1, b2 = rank_half_bound(G)
                checked += 1
                if e0 > b1 or e0 > b2:
                    failures.append({"n": n, "edges": edges, "e0": e0, "b1": b1, "b2": b2})
                    break
            if failures:
                break
    # Discriminative controls.
    controls = []
    graphs = {
        "K4": nx.complete_graph(4),
        "K33": nx.complete_bipartite_graph(3, 3),
        "dumbbell": nx.Graph([(0,1),(1,2),(2,0),(2,3),(3,4),(4,5),(5,3)]),
        "three_cycle_path": nx.Graph([(0,1),(1,2),(2,0),(2,3),(3,4),(4,5),(5,3),(3,6),(6,7),(7,8),(8,3)]),
    }
    for name, G in graphs.items():
        n = G.number_of_nodes(); edges = list(G.edges())
        controls.append({"name": name, "e0": e0_fast(n, edges),
                         "bounds": rank_half_bound(G)})
    out = {"checked": checked, "failures": failures, "controls": controls}
    p = ROOT / "decycling_results/finiten/r2471_rank_half_bound_gate.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)
    assert not failures


if __name__ == "__main__":
    main()
