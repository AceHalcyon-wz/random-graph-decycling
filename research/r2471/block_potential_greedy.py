# -*- coding: utf-8 -*-
"""Greedy deletion guided by the block cycle-rank potential."""
import json
import sys
import time
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2471.core_rank_threshold import sample_er


def potential(G):
    total = 0
    for comp in nx.connected_components(G):
        H = G.subgraph(comp)
        cyclic_blocks = 0
        for block in nx.biconnected_components(H):
            B = H.subgraph(block)
            r = B.number_of_edges() - B.number_of_nodes() + 1
            total += r // 2
            if r >= 1:
                cyclic_blocks += 1
        total += max(0, cyclic_blocks - 1)
    return total


def run(n, c, seed, look=12):
    rng = np.random.default_rng(seed)
    edges = sample_er(n, c, rng)
    G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges.tolist())
    deleted = []
    t0 = time.time()
    while True:
        phi = potential(G)
        if phi == 0:
            break
        deg = dict(G.degree())
        cand = sorted(G.nodes(), key=lambda v: (-deg[v], v))[:look]
        best = None
        for v in cand:
            H = G.copy(); H.remove_node(v)
            score = phi - potential(H)
            if best is None or score > best[0]:
                best = (score, v)
        if best[0] <= 0:
            for v in G.nodes():
                H = G.copy(); H.remove_node(v)
                score = phi - potential(H)
                if score > best[0]:
                    best = (score, v)
        if best[0] <= 0:
            raise RuntimeError("nonpositive potential reduction")
        deleted.append(best[1]); G.remove_node(best[1])
    # Independent pseudoforest verification by components.
    bad_comps = []
    for comp in nx.connected_components(G):
        H = G.subgraph(comp)
        if H.number_of_edges() > H.number_of_nodes():
            bad_comps.append((H.number_of_nodes(), H.number_of_edges(), sorted(comp)[:20]))
    ok = not bad_comps
    if not ok:
        print("BAD", bad_comps, "phi", potential(G), flush=True)
        for comp in nx.connected_components(G):
            H = G.subgraph(comp)
            if H.number_of_edges() > H.number_of_nodes():
                blocks = []
                for block in nx.biconnected_components(H):
                    B = H.subgraph(block)
                    blocks.append((B.number_of_nodes(), B.number_of_edges(),
                                   B.number_of_edges() - B.number_of_nodes() + 1))
                print("BLOCKS", sorted(blocks, key=lambda z: -z[2])[:20], flush=True)
    return {"n": n, "c": c, "seed": seed, "look": look, "deleted": len(deleted),
            "E0_frac": len(deleted) / n, "ok": bool(ok), "sec": time.time() - t0}


def main():
    out = []
    for n in (200, 400, 800):
        for seed in (1, 2):
            row = run(n, 3.0, seed)
            out.append(row); print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2471_block_potential_greedy.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
