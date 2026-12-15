# -*- coding: utf-8 -*-
"""One R2499 probe: degree-biased random core deletion."""
import json, sys
from pathlib import Path
import networkx as nx
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er

def delete(G,alpha,rng):
    H=G.copy(); deleted=0
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        nodes=np.array(list(C.nodes()),int); deg=np.array([C.degree(int(v)) for v in nodes],float)
        w=deg**alpha
        if not np.isfinite(w).all(): w=(deg==deg.max()).astype(float)
        w=w/w.sum(); v=int(rng.choice(nodes,p=w)); H.remove_node(v); deleted+=1
    return deleted

def main():
    rows=[]
    for n in (1000,2000):
        for alpha in (0.0,0.5,1.0,2.0,4.0,8.0,100.0):
            vals=[]
            for seed in (1,2,3):
                u,v=sample_er(n,3.0,9000+n+seed); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
                vals.append(delete(G,alpha,np.random.default_rng(seed)))
            rows.append({"n":n,"alpha":alpha,"deletions":vals,"mean_density":float(np.mean(vals)/n)})
    p=ROOT/"decycling_results/finiten/r2499_degree_biased_probe.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()
