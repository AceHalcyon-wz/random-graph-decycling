# -*- coding: utf-8 -*-
import json, sys, time
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er

def weak_inv(G):
    H=G.copy(); inv=0; steps=0; gaps=[]
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        scores={}; md=max(C.degree(v) for v in C)
        for v in C:
            dv=C.degree(v); scores[v]=dv-sum(C.degree(int(u)) for u in C.neighbors(v))/dv
        v=max(scores,key=scores.get); inv+=C.degree(v)<md; gaps.append(scores[v]-max(scores[u] for u in C if C.degree(u)==md)); H.remove_node(v); steps+=1
    return {"steps":steps,"inversions":inv,"mean_gap":sum(gaps)/len(gaps),"max_gap":max(gaps)}

def main():
    rows=[]
    for n in (1000,5000):
        u,v=sample_er(n,3.0,1); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist())); t=time.time(); rows.append({"n":n,**weak_inv(G),"sec":time.time()-t})
    p=ROOT/"decycling_results/finiten/r2511_weak_inversion_probe.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()
