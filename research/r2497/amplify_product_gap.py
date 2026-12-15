# -*- coding: utf-8 -*-
"""Test tensor and Cartesian amplification of degree-sequence LP gap."""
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
def main():
    rows=[]
    for op in ("tensor","cartesian"):
        for s in range(2,13):
            if op=="tensor":
                A=nx.tensor_product(graph(LOW),nx.complete_graph(s)); B=nx.tensor_product(graph(HIGH),nx.complete_graph(s))
            else:
                A=nx.cartesian_product(graph(LOW),nx.complete_graph(s)); B=nx.cartesian_product(graph(HIGH),nx.complete_graph(s))
            da=sorted(dict(A.degree()).values()); db=sorted(dict(B.degree()).values())
            la,lb=lp(A),lp(B)
            rows.append({"op":op,"s":s,"n":A.number_of_nodes(),"same_degree_sequence":da==db,"low":la,"high":lb,"gap":lb-la,"gap_per_vertex":(lb-la)/A.number_of_nodes()})
    p=ROOT/"decycling_results/finiten/r2497_product_gap_amplification.json"; p.write_text(json.dumps({"rows":rows},indent=1),encoding="utf-8")
    print(json.dumps({"rows":rows}),flush=True)
if __name__=="__main__": main()
