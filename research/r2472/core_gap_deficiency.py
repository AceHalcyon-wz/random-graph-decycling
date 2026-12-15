# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast


def consider(n, edges, records):
    G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
    if not nx.is_connected(G) or min(dict(G.degree()).values()) < 2:
        return
    e0 = e0_fast(n, edges)
    if e0 < 2:
        return
    m = len(edges); delta = 3*n - 2*m
    if delta not in records or n < records[delta]["n"]:
        records[delta] = {"n":n,"m":m,"delta":delta,"e0":e0,"edges":edges}


def main():
    records = {}
    for n in range(4, 8):
        pairs = [(i,j) for i in range(n) for j in range(i+1,n)]
        for em in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if em >> i & 1]
            consider(n, edges, records)
    rng = np.random.default_rng(24735)
    for n in (8,9,10,12,14):
        for rep in range(5000):
            p = float(rng.uniform(0.25,0.55))
            G = nx.gnp_random_graph(n,p,seed=int(rng.integers(1<<30)))
            consider(n,list(G.edges()),records)
    out = {"records":records,"min_delta":min(records) if records else None}
    p = ROOT / "decycling_results/finiten/r2472_core_gap_deficiency.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__ == "__main__":
    main()
