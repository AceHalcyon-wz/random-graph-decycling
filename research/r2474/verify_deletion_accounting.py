# -*- coding: utf-8 -*-
"""Exact gate for dynamic-degree deletion accounting."""
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast


def ranks_and_components(G):
    ranks=[]; unicyclic=0
    for comp in nx.connected_components(G):
        H=G.subgraph(comp)
        r=H.number_of_edges()-H.number_of_nodes()+1
        ranks.append(r)
        unicyclic += r==1
    return sum(ranks),unicyclic


def sequence_accounting(n,edges,order):
    G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
    r0,_=ranks_and_components(G)
    total=0; records=[]
    for v in order:
        if v not in G: continue
        comp=nx.node_connected_component(G,v)
        d=G.degree(v)
        H=G.copy(); H.remove_node(v)
        k=nx.number_connected_components(H.subgraph(comp-{v}))
        total += d-k
        records.append((v,d,k))
        G.remove_node(v)
    r_final,unicyclic=ranks_and_components(G)
    return r0,total,r_final,unicyclic,records


def main():
    rng=np.random.default_rng(24745)
    checked=0; failures=[]; bound_fail=[]
    for n in range(2,7):
        pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
        for em in range(1<<len(pairs)):
            edges=[pairs[i] for i in range(len(pairs)) if em>>i&1]
            G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
            if not nx.is_connected(G): continue
            ranks=[G.subgraph(c).number_of_edges()-G.subgraph(c).number_of_nodes()+1 for c in nx.connected_components(G)]
            psi=sum(max(0,r-1) for r in ranks)
            e0=e0_fast(n,edges)
            if e0>psi: bound_fail.append((n,edges,e0,psi))
            for rep in range(5):
                order=list(range(n)); rng.shuffle(order)
                r0,total,rf,uni,rec=sequence_accounting(n,edges,order)
                checked+=1
                if total!=r0-rf:
                    failures.append({"n":n,"edges":edges,"order":order,"r0":r0,"total":total,"rf":rf})
                    break
            if failures or bound_fail: break
        if failures or bound_fail: break
    # Control: two disjoint cycles have r=2, unicyclic components=2, so a
    # deletion sequence ending there must satisfy total=r0-2, not r0.
    edges=[(0,1),(1,2),(2,0),(3,4),(4,5),(5,3)]
    r0,total,rf,uni,rec=sequence_accounting(6,edges,list(range(6)))
    theta_edges=[(0,1),(1,4),(0,2),(2,4),(0,3),(3,4),
                 (5,6),(6,9),(5,7),(7,9),(5,8),(8,9)]
    r0t,totalt,rft,unit,rect=sequence_accounting(10,theta_edges,[1,6])
    assert r0t==4 and totalt==2 and rft==2 and unit==2
    out={"checked":checked,"failures":failures,"bound_failures":bound_fail,
         "control":{"r0":r0,"total":total,"r_final":rf,"unicyclic":uni},
         "component_tax_control":{"r0":r0t,"total":totalt,"r_final":rft,"unicyclic":unit}}
    p=ROOT/"decycling_results/finiten/r2474_deletion_accounting_gate.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)
    assert not failures and not bound_fail


if __name__=="__main__":
    main()
