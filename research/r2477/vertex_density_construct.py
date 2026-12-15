# -*- coding: utf-8 -*-
"""Construct pseudoforests from the vertex density LP floor set."""
import json
import sys
import time
from pathlib import Path

import networkx as nx
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er,extend
from research.r2477.vertex_density_lp import solve
from research.r2477.density_lp import separate,small_cuts


def verify(n,edges,mask):
    G=nx.Graph(); G.add_nodes_from(i for i in range(n) if mask>>i&1); G.add_edges_from((int(a),int(b)) for a,b in edges if mask>>int(a)&1 and mask>>int(b)&1)
    return all(H.number_of_edges()<=H.number_of_nodes() for H in (G.subgraph(c) for c in nx.connected_components(G)))


def main():
    rng=np.random.default_rng(24772); out=[]
    for n in (100,200):
        edges=sample_er(n,3.0,rng); cuts=small_cuts(n,edges,6); t0=time.time()
        for it in range(40):
            lp,x,z=solve(n,edges,cuts); val,mask=separate(n,edges,x,z)
            if val<=1e-7: break
            cuts.add(mask)
        floor=int(sum(1<<v for v in range(n) if x[v]>=1-1e-7))
        K,frac_count,rejected=extend(n,edges,x,"desc")
        final_mask=floor
        # extend() does not return the mask; verify floor only and report K.
        row={"n":n,"lp":lp,"K":K,"K_n":K/n,"floor":floor.bit_count(),"floor_n":floor.bit_count()/n,
             "floor_pf":verify(n,edges,floor),"frac_count":frac_count,"rejected":rejected,"rounds":it+1,"sec":time.time()-t0}
        out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2477_density_construct.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__": main()
