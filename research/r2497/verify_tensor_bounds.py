# -*- coding: utf-8 -*-
"""Verify the tensor-product degree-sequence separation bounds."""
import json, sys
from fractions import Fraction
from pathlib import Path
import networkx as nx
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import load_form_lp, cost_and_g

LOW=[(0,3),(0,4),(0,5),(1,2),(3,5),(4,5)]
HIGH=[(0,1),(0,2),(0,3),(3,4),(3,5),(4,5)]
CYCLE={frozenset(e) for e in [(0,1),(1,3),(3,2),(2,0)]}

def base(edges):
    G=nx.Graph(); G.add_nodes_from(range(6)); G.add_edges_from(edges); return G

def tensor_with_labels(G,s,offset=0):
    T=nx.tensor_product(G,nx.complete_graph(s))
    mp={node:offset+node[0]*s+node[1] for node in T.nodes()}
    return nx.relabel_nodes(T,mp,copy=True), list(T.edges())

def low_load_field(s):
    D=nx.Graph(); D.add_nodes_from(range(4)); D.add_edges_from([(0,1),(0,2),(0,3),(1,3),(2,3)])
    A,ea=tensor_with_labels(D,s,0)
    B,eb=tensor_with_labels(nx.complete_graph(2),s,A.number_of_nodes())
    G=nx.Graph(); G.add_nodes_from(range(A.number_of_nodes()+B.number_of_nodes()))
    u=[]; v=[]; loads=[]
    for a,b in ea:
        u.append(a[0]*s+a[1]); v.append(b[0]*s+b[1]); G.add_edge(u[-1],v[-1])
        loads.append(1.0/(2*s-3) if frozenset((a[0],b[0])) in CYCLE else 0.0)
    off=A.number_of_nodes()
    for a,b in eb:
        u.append(off+a[0]*s+a[1]); v.append(off+b[0]*s+b[1]); G.add_edge(u[-1],v[-1])
        loads.append(1.0/(s-2))
    return G,np.array(u,int),np.array(v,int),np.array(loads)

def high_theta_bound(s):
    # Leaves 1,2 at upper bound; vertex 0 at zero; triangle 3,4,5 at one half.
    val=Fraction(2*s)
    val += Fraction(s,2)*(Fraction(3*(s-1),3*s-4)+Fraction(4*(s-1),2*s-3))
    return val

def main():
    rows=[]
    for s in range(3,13):
        L=nx.tensor_product(base(LOW),nx.complete_graph(s)); H=nx.tensor_product(base(HIGH),nx.complete_graph(s))
        dl=sorted(dict(L.degree()).values()); dh=sorted(dict(H.degree()).values())
        def lp(G):
            G=nx.convert_node_labels_to_integers(G); e=list(G.edges())
            return load_form_lp(G.number_of_nodes(),np.array([a for a,b in e],int),np.array([b for a,b in e],int))[0]
        low_lp=lp(L); high_lp=lp(H)
        G,u,v,loads=low_load_field(s); explicit=cost_and_g(G.number_of_nodes(),u,v,loads)[0]
        hb=high_theta_bound(s)
        rows.append({"s":s,"n":6*s,"same_degree_sequence":dl==dh,"low_lp":low_lp,"high_lp":high_lp,
                     "low_explicit_cost":explicit,"low_upper":3*s+3,"high_theta_lower":float(hb),
                     "high_simple_lower":3.5*s,"gap":high_lp-low_lp,
                     "checks":{"low_explicit_ge_lp":explicit+1e-7>=low_lp,"high_theta_le_lp":float(hb)<=high_lp+1e-7}})
    out={"rows":rows}
    p=ROOT/"decycling_results/finiten/r2497_tensor_bounds_verify.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()
