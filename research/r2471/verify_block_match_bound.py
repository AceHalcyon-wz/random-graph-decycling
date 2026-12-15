# -*- coding: utf-8 -*-
"""Exact gate for the block cycle-rank plus cyclic-block matching bound."""
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast


def bounds(G):
    match = 0
    old_tax = 0
    naive = 0
    total_rank = 0
    for comp in nx.connected_components(G):
        H = G.subgraph(comp)
        b = 0
        rsum = 0
        qsum = 0
        for block in nx.biconnected_components(H):
            B = H.subgraph(block)
            r = B.number_of_edges() - B.number_of_nodes() + 1
            match += r // 2
            naive += r // 2
            qsum += r // 2
            rsum += r
            b += r >= 1
        match += b // 2
        old_tax += qsum + max(0, b - 1)
        total_rank += rsum
    return match, old_tax, naive, total_rank // 2


def main():
    rng = np.random.default_rng(24715)
    checked = 0
    failures = []
    naive_fail = 0
    old_tax_fail = 0
    for n in range(2, 7):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for em in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if em >> i & 1]
            G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
            if not nx.is_connected(G):
                continue
            e0 = e0_fast(n, edges)
            bm, bo, bn, br = bounds(G)
            checked += 1
            naive_fail += bn < e0
            old_tax_fail += bo < e0
            if e0 > bm or e0 > br:
                failures.append({"n": n, "edges": edges, "e0": e0,
                                 "block_match": bm, "rank_half": br})
                break
        if failures:
            break
    if not failures:
        for n in (7, 8, 9, 10, 12):
            for rep in range(300):
                G = nx.gnp_random_graph(n, float(rng.uniform(0.2, 0.9)),
                                        seed=int(rng.integers(1 << 30)))
                if not nx.is_connected(G):
                    continue
                edges = list(G.edges())
                e0 = e0_fast(n, edges)
                bm, bo, bn, br = bounds(G)
                checked += 1
                naive_fail += bn < e0
                old_tax_fail += bo < e0
                if e0 > bm or e0 > br:
                    failures.append({"n": n, "edges": edges, "e0": e0,
                                     "block_match": bm, "rank_half": br})
                    break
            if failures:
                break
    controls = []
    graphs = {
        "figure8": nx.Graph([(0,1),(1,2),(2,0),(0,3),(3,4),(4,0)]),
        "K4": nx.complete_graph(4),
        "K33": nx.complete_bipartite_graph(3, 3),
        "three_cycle_path": nx.Graph([(0,1),(1,2),(2,0),(2,3),(3,4),(4,5),(5,3),(3,6),(6,7),(7,8),(8,3)]),
        "four_cycle_star": nx.Graph([(0,1),(1,2),(2,0),(0,3),(3,4),(4,0),(0,5),(5,6),(6,0),(0,7),(7,8),(8,0)]),
    }
    for name, G in graphs.items():
        n = G.number_of_nodes(); edges = list(G.edges())
        controls.append({"name": name, "e0": e0_fast(n, edges), "bounds": bounds(G)})
    out = {"checked": checked, "failures": failures, "naive_failures": naive_fail,
           "old_tax_failures": old_tax_fail, "controls": controls}
    p = ROOT / "decycling_results/finiten/r2471_block_match_bound_gate.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)
    assert not failures


if __name__ == "__main__":
    main()
