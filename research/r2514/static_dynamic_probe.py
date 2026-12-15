# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))

def static_envelope(C):
    for k in set(dict(C.degree()).values()):
        if not any(C.degree(v)==k and all(C.degree(int(u))==2 for u in C.neighbors(v)) for v in C):
            return False
    return True

def dynamic_inversion(G):
    H=G.copy(); seq=[]
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        scores={v:C.degree(v)-sum(C.degree(int(u)) for u in C.neighbors(v))/C.degree(v) for v in C}
        v=max(scores,key=scores.get); md=max(C.degree(x) for x in C)
        seq.append((v,C.degree(v),md,scores[v])); H.remove_node(v)
    return seq

def main():
    bad=[]
    for G in nx.graph_atlas_g():
        if G.number_of_nodes()==0 or G.number_of_nodes()>7: continue
        C=nx.k_core(G,2)
        if C.number_of_nodes()==0 or not static_envelope(C): continue
        seq=dynamic_inversion(G)
        if any(d<md for _,d,md,_ in seq): bad.append({"n":G.number_of_nodes(),"edges":list(G.edges()),"sequence":seq})
    out={"counterexamples":len(bad),"examples":bad[:5]}
    p=ROOT/"decycling_results/finiten/r2514_static_dynamic_counterexample.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()
