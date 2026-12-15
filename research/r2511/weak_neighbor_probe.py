# -*- coding: utf-8 -*-
"""One R2511 probe: CoreHD weak-neighbor deletion on ER 2-cores."""
import json, sys, time
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er

def weak_deletions(G):
    H=G.copy(); d=0
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        best=None; best_score=-1e100
        for v in C:
            dv=C.degree(v); score=dv-sum(C.degree(int(u)) for u in C.neighbors(v))/dv
            if score>best_score: best_score=score; best=v
        H.remove_node(best); d+=1
    return d

def degree_deletions(G):
    H=G.copy(); d=0
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        v=max(C.nodes(),key=lambda x:C.degree(x)); H.remove_node(v); d+=1
    return d

def main():
    rows=[]
    for n in (500,1000,2000):
        for seed in (1,2,3):
            u,v=sample_er(n,3.0,seed); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
            t=time.time(); base=degree_deletions(G); weak=weak_deletions(G)
            rows.append({"n":n,"seed":seed,"degree":base,"weak":weak,"gain":base-weak,"sec":time.time()-t})
    p=ROOT/"decycling_results/finiten/r2511_weak_neighbor_probe.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()
