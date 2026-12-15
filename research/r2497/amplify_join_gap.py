# -*- coding: utf-8 -*-
"""Amplify degree-sequence LP gap by joining a clique."""
import json, sys
from pathlib import Path
import networkx as nx
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import load_form_lp
LOW=[(0,3),(0,4),(0,5),(1,2),(3,5),(4,5)]
HIGH=[(0,1),(0,2),(0,3),(3,4),(3,5),(4,5)]
def graph(edges):
    G=nx.Graph(); G.add_nodes_from(range(6)); G.add_edges_from(edges); return G
def lp(G):
    G=nx.convert_node_labels_to_integers(G); e=list(G.edges())
    u=np.array([a for a,b in e],int); v=np.array([b for a,b in e],int)
    return load_form_lp(G.number_of_nodes(),u,v)[0]
def join_clique(G,t):
    H=nx.disjoint_union(G,nx.complete_graph(t)); n=G.number_of_nodes()
    H.add_edges_from((i,n+j) for i in range(n) for j in range(t))
    return H
def main():
    rows=[]
    for t in range(1,9):
        A=join_clique(graph(LOW),t); B=join_clique(graph(HIGH),t)
        da=sorted(dict(A.degree()).values()); db=sorted(dict(B.degree()).values())
        la,lb=lp(A),lp(B)
        rows.append({"t":t,"n":A.number_of_nodes(),"same_degree_sequence":da==db,"low":la,"high":lb,"gap":lb-la,"gap_per_vertex":(lb-la)/A.number_of_nodes()})
    p=ROOT/"decycling_results/finiten/r2497_join_gap_amplification.json"; p.write_text(json.dumps({"rows":rows},indent=1),encoding="utf-8")
    print(json.dumps({"rows":rows}),flush=True)
if __name__=="__main__": main()
