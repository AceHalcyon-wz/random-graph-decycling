# -*- coding: utf-8 -*-
"""Independent-set seeding followed by pseudoforest repair."""
import json
import sys
import time
from pathlib import Path

import networkx as nx
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from decycling.graphthy.graphs import sample_regular_edges_swap


def independent_seed(G,order):
    S=set()
    for v in order:
        if all(u not in S for u in G[v]): S.add(v)
    return S


def repair(G,S,batch=0.02):
    S=set(S); rounds=0
    while True:
        H=G.copy(); H.remove_nodes_from(S)
        bad=[]
        for comp in nx.connected_components(H):
            B=H.subgraph(comp)
            if B.number_of_edges()>B.number_of_nodes(): bad.append(B)
        if not bad: return S,rounds
        for B in bad:
            deg=dict(B.degree())
            k=max(1,int(np.ceil(batch*B.number_of_nodes())))
            victims=sorted(deg,key=lambda v:(-deg[v],v))[:k]
            S.update(victims)
        rounds+=1


def main():
    rng=np.random.default_rng(24742)
    out=[]
    for model in ("er3","reg5"):
        n=3000
        if model=="er3": edges=sample_er(n,3.0,rng)
        else:
            lo,hi=sample_regular_edges_swap(n,5,rng)
            edges=np.column_stack([lo,hi])
        G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges.tolist())
        for mode in ("random","degasc","degdesc"):
            order=list(range(n)); rng.shuffle(order)
            if mode=="degasc": order.sort(key=lambda v:G.degree(v))
            if mode=="degdesc": order.sort(key=lambda v:-G.degree(v))
            t0=time.time(); S0=independent_seed(G,order); S,rounds=repair(G,S0)
            row={"model":model,"mode":mode,"n":n,"seed":len(S0),"seed_frac":len(S0)/n,
                 "deleted":len(S),"frac":len(S)/n,"rounds":rounds,"sec":time.time()-t0}
            out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2474_independent_repair.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
