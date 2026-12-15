# -*- coding: utf-8 -*-
"""Greedy deletion by exact excess-cycle potential reduction."""
import json
import sys
import time
from pathlib import Path

import networkx as nx
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er


def comp_ranks(G):
    out=[]
    for comp in nx.connected_components(G):
        H=G.subgraph(comp)
        out.append(H.number_of_edges()-H.number_of_nodes()+1)
    return out


def psi_from_ranks(ranks):
    return sum(max(0,r-1) for r in ranks)


def run(n,c,seed,look=8):
    rng=np.random.default_rng(seed)
    edges=sample_er(n,c,rng)
    G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges.tolist())
    deleted=[]; t0=time.time()
    while True:
        ranks=comp_ranks(G); psi=psi_from_ranks(ranks)
        if psi==0: break
        deg=dict(G.degree())
        cand=sorted(G.nodes(),key=lambda v:(-deg[v],v))[:look]
        best=None
        for v in cand:
            H=G.copy(); H.remove_node(v)
            reduction=psi-psi_from_ranks(comp_ranks(H))
            if best is None or reduction>best[0]: best=(reduction,v)
        if best[0]<=0:
            # Fall back to any vertex with positive reduction.
            for v in G.nodes():
                H=G.copy(); H.remove_node(v)
                reduction=psi-psi_from_ranks(comp_ranks(H))
                if reduction>best[0]: best=(reduction,v)
        if best[0]<=0: raise RuntimeError("no positive reduction")
        deleted.append(best[1]); G.remove_node(best[1])
    ok=all(H.number_of_edges()<=H.number_of_nodes() for H in (G.subgraph(c) for c in nx.connected_components(G)))
    return {"n":n,"c":c,"seed":seed,"look":look,"deleted":len(deleted),"frac":len(deleted)/n,
            "ok":bool(ok),"sec":time.time()-t0}


def main():
    out=[]
    for n in (200,400,800):
        row=run(n,3.0,24743,look=8); out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2474_psi_greedy.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
