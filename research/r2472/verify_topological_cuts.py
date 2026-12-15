# -*- coding: utf-8 -*-
"""Exact gate for subdivision invariance and topological-minor cuts."""
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast


def subdivide(edges, edge_index):
    a,b = edges[edge_index]
    z = max(max(e) for e in edges) + 1
    out = [e for i,e in enumerate(edges) if i != edge_index]
    out += [(a,z),(z,b)]
    return out,z


def main():
    checked = 0
    failures = []
    for n in range(3,7):
        pairs = [(i,j) for i in range(n) for j in range(i+1,n)]
        for em in range(1<<len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if em>>i&1]
            G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
            if not nx.is_connected(G):
                continue
            base = e0_fast(n,edges)
            for ei in range(len(edges)):
                sub,z = subdivide(edges,ei)
                val = e0_fast(n+1,sub)
                checked += 1
                if val != base:
                    failures.append({"n":n,"edges":edges,"edge":ei,"base":base,"sub":val})
                    break
            if failures:
                break
        if failures:
            break
    # Topological cut control on K33 and a subdivision.
    H = [(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5)]
    sub,_ = subdivide(H,0)
    controls = []
    for name,edges in (("K33",H),("K33_subdivision",sub)):
        n = 6 if name=="K33" else 7
        controls.append({"name":name,"e0":e0_fast(n,edges)})
    out={"subdivision_checks":checked,"failures":failures,"controls":controls}
    p=ROOT/"decycling_results/finiten/r2472_topological_cut_gate.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)
    assert not failures


if __name__ == "__main__":
    main()
