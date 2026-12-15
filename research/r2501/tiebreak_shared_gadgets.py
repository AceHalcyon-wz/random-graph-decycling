# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2501.tiebreak_connected_gadgets import extrema,GADGET

def build_shared(k):
    G=nx.Graph(); parent=list(range(6*k))
    def find(x):
        while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
        return x
    def union(a,b):
        a,b=find(a),find(b)
        if a!=b: parent[b]=a
    for i in range(1,k): union(6*(i-1)+3,6*i+3)
    mp={}; nodes=[]
    for i in range(k):
        for a in range(6):
            r=find(6*i+a)
            if r not in mp: mp[r]=len(nodes); nodes.append(r)
    for i in range(k):
        for a,b in GADGET: G.add_edge(mp[find(6*i+a)],mp[find(6*i+b)])
    return G

def main():
    rows=[]
    for k in (1,2,3,4):
        G=build_shared(k); (lo,hi),_=extrema(G); delta=max(dict(G.degree()).values())
        rows.append({"k":k,"n":G.number_of_nodes(),"delta":delta,"min":lo,"max":hi,"spread":hi-lo,"core_components":nx.number_connected_components(nx.k_core(G,2))})
    p=ROOT/"decycling_results/finiten/r2501_tiebreak_shared_gadgets.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()
