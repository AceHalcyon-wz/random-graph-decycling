# -*- coding: utf-8 -*-
"""Realize the cycle-rank retention bound by explicit block deletion."""
import json
import sys
import time
from pathlib import Path

import networkx as nx
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2476.rank_bound_local_search import search,rank_cost


def repair_mask(n,edges,mask):
    G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges.tolist())
    A={v for v in range(n) if mask>>v&1}
    H=G.subgraph(A).copy()
    deleted=set(range(n))-A
    # Reduce every block to tree/unicyclic.
    while True:
        target=None
        for B in nx.biconnected_components(H):
            BH=H.subgraph(B)
            r=BH.number_of_edges()-BH.number_of_nodes()+1
            if r>=2:
                target=BH; break
        if target is None: break
        v=max(target.nodes(),key=lambda z:(target.degree(z),z))
        deleted.add(v); H.remove_node(v)
    # Break all but one unicyclic block in each component.
    while True:
        changed=False
        for comp in nx.connected_components(H):
            blocks=[]
            for B in nx.biconnected_components(H.subgraph(comp)):
                BH=H.subgraph(B)
                if BH.number_of_edges()==BH.number_of_nodes(): blocks.append(BH)
            for BH in blocks[1:]:
                cyc=nx.cycle_basis(BH)[0]
                v=cyc[0]
                deleted.add(v); H.remove_node(v); changed=True
                break
            if changed: break
        if not changed: break
    ok=all(B.number_of_edges()<=B.number_of_nodes() for B in (H.subgraph(c) for c in nx.connected_components(H)))
    return len(deleted),ok,sorted(deleted)


def main():
    rng=np.random.default_rng(24760)
    out=[]
    for n in (200,400):
        edges=sample_er(n,3.0,rng)
        t0=time.time(); best,mask,cache=search(n,edges,steps=40000,seed=24761)
        bound=rank_cost(n,edges,mask)
        actual,ok,dele=repair_mask(n,edges,mask)
        row={"n":n,"bound":bound,"bound_n":bound/n,"actual":actual,"actual_n":actual/n,
             "ok":ok,"sec":time.time()-t0}
        out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2476_rank_bound_repair.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
