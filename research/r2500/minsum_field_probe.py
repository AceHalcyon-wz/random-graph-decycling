# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2500.minsum_decycler import minsum, repair
from research.finiten.lp_load_field import sample_er

def fluid_deletions(G):
    H=G.copy(); d=0
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        v=max(C.nodes(),key=lambda x:C.degree(x)); H.remove_node(v); d+=1
    return d

def main():
    rows=[]
    for n in (200,500):
        for seed in (1,2):
            u,v=sample_er(n,3.0,seed); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
            C=nx.k_core(G,2); nodes=list(C.nodes())
            _,stats,H,t=minsum(G,maxit=300,seed=seed,return_fields=True)
            score=H[:,0]-np.max(H[:,1:],axis=1)
            order=[nodes[i] for i in np.argsort(score)[::-1]]
            base=fluid_deletions(G)
            for frac in (0.05,0.10,0.13,0.15,0.18,0.20,0.25):
                k=int(round(frac*n)); seeds=set(order[:k]); H2,extra=repair(G,seeds)
                rows.append({"n":n,"seed":seed,"frac":frac,"k":k,"repair":len(extra),"deleted":n-H2.number_of_nodes(),"density":(n-H2.number_of_nodes())/n,"fluid":base,"score_range":[float(score.min()),float(score.max())]})
    p=ROOT/"decycling_results/finiten/r2500_minsum_field_probe.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()
