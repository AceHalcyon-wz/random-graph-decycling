# -*- coding: utf-8 -*-
"""One R2516 probe: kick-and-addback local search for induced pseudoforests."""
import json, random, sys, time
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er
from research.r2500.addback_probe import deletion_set

def is_pseudoforest(G):
    C=nx.k_core(G,2)
    return C.number_of_edges()==0 or all(C.degree(v)==2 for v in C)

def local_search(G,kept,iterations=200,seed=0):
    rng=random.Random(seed); H=kept.copy(); deleted=set(G.nodes())-set(H.nodes()); best=H.number_of_nodes(); accepted=0
    for it in range(iterations):
        if not deleted or H.number_of_nodes()==0: break
        u=rng.choice(list(H.nodes())); H.remove_node(u); deleted.add(u)
        cand=list(deleted-{u}); rng.shuffle(cand); added=[]
        for v in cand:
            if v in H: continue
            nb=list(G.neighbors(v)); H.add_node(v); H.add_edges_from((v,w) for w in nb if w in H)
            if is_pseudoforest(H): added.append(v); deleted.discard(v)
            else:
                H.remove_node(v)
                for w in nb:
                    if w in H: H.remove_edge(v,w)
        if added:
            accepted+=1; best=max(best,H.number_of_nodes())
        else:
            H.add_node(u); H.add_edges_from((u,w) for w in G.neighbors(u) if w in H); deleted.discard(u)
    return H,{"iterations":iterations,"accepted":accepted,"best_kept":best,"final_kept":H.number_of_nodes(),"deleted":G.number_of_nodes()-H.number_of_nodes()}

def main():
    rows=[]
    for n in (500,1000):
        for seed in (1,2):
            u,v=sample_er(n,3.0,seed); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
            kept,deleted=deletion_set(G); t=time.time(); H,stats=local_search(G,kept,200,seed)
            rows.append({"n":n,"seed":seed,"initial_deleted":len(deleted),**stats,"sec":time.time()-t})
    p=ROOT/"decycling_results/finiten/r2516_local_search_probe.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()
