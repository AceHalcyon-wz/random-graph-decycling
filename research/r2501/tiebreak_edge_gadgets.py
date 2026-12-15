# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2501.tiebreak_connected_gadgets import extrema,GADGET

def build(k):
    G=nx.Graph()
    for i in range(k):
        off=6*i; G.add_nodes_from(range(off,off+6)); G.add_edges_from((off+a,off+b) for a,b in GADGET)
    for i in range(k-1):
        a=6*i; b=6*(i+1); G.add_edge(a,b); G.add_edge(a+5,b+5)
    return G

def main():
    rows=[]
    for k in (1,2,3):
        G=build(k); (lo,hi),_=extrema(G); delta=max(dict(G.degree()).values())
        rows.append({"k":k,"n":G.number_of_nodes(),"delta":delta,"min":lo,"max":hi,"spread":hi-lo,"core_components":nx.number_connected_components(nx.k_core(G,2))})
    p=ROOT/"decycling_results/finiten/r2501_tiebreak_edge_gadgets.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()
