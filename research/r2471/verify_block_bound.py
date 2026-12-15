# -*- coding: utf-8 -*-
"""Exact gate for the corrected block cycle-rank pseudoforest deletion bound."""
import json
import sys
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def is_pf(G):
    return all(H.number_of_edges() <= H.number_of_nodes()
               for H in (G.subgraph(c) for c in nx.connected_components(G)))


def e0_exact(G):
    n = G.number_of_nodes()
    best = 0
    for mask in range(1 << n):
        k = mask.bit_count()
        if k <= best:
            continue
        H = G.subgraph([v for v in range(n) if mask >> v & 1])
        if is_pf(H):
            best = k
    return n - best


def phi_corrected(G):
    total = 0
    naive = 0
    for comp in nx.connected_components(G):
        H = G.subgraph(comp)
        cyclic = 0
        for block in nx.biconnected_components(H):
            B = H.subgraph(block)
            r = B.number_of_edges() - B.number_of_nodes() + 1
            total += r // 2
            naive += r // 2
            cyclic += r >= 1
        total += max(0, cyclic - 1)
    return total, naive


def main():
    rows = []
    failures = []
    naive_fail = 0
    equality = 0
    for n in range(2, 7):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for em in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if em >> i & 1]
            G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
            if not nx.is_connected(G):
                continue
            e0 = e0_exact(G)
            phi, naive = phi_corrected(G)
            if naive < e0:
                naive_fail += 1
            if phi < e0:
                failures.append({"n": n, "edges": edges, "e0": e0, "phi": phi})
                break
            equality += phi == e0
            rows.append((n, e0, phi))
        if failures:
            break
    # Discriminative controls.
    controls = []
    F8 = nx.Graph([(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)])
    K4 = nx.complete_graph(4)
    C6 = nx.cycle_graph(6)
    for name, G in (("figure8", F8), ("K4", K4), ("C6", C6)):
        controls.append({"name": name, "e0": e0_exact(G),
                         "phi": phi_corrected(G)[0], "naive": phi_corrected(G)[1]})
    out = {"connected_graphs_checked": len(rows), "failures": failures,
           "naive_failures": naive_fail, "equality_cases": equality,
           "controls": controls,
           "max_phi_minus_e0": max((p - e for _, e, p in rows), default=None)}
    p = ROOT / "decycling_results/finiten/r2471_block_bound_gate.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)
    assert not failures


if __name__ == "__main__":
    main()
