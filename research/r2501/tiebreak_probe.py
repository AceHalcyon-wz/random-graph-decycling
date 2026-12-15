# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))

def deletions(G,mode,seed=0):
    H=G.copy(); rng=np.random.default_rng(seed); d=0
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        md=max(C.degree(v) for v in C); cand=[v for v in C if C.degree(v)==md]
        if mode=="min": v=min(cand)
        elif mode=="max": v=max(cand)
        else: v=int(rng.choice(cand))
        H.remove_node(v); d+=1
    return d

def main():
    bad=[]; maxdiff=0; total=0
    for G in nx.graph_atlas_g():
        n=G.number_of_nodes()
        if n==0 or n>7: continue
        total+=1; vals=[deletions(G,m) for m in ("min","max","random")]
        diff=max(vals)-min(vals)
        if diff>maxdiff: maxdiff=diff
        if diff>0: bad.append({"n":n,"edges":list(G.edges()),"vals":vals})
    out={"graphs":total,"maxdiff":maxdiff,"nontrivial":len(bad),"examples":bad[:10]}
    p=ROOT/"decycling_results/finiten/r2501_tiebreak_probe.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()
