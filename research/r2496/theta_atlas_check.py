# -*- coding: utf-8 -*-
"""Check whether theta=1/2 is universally optimal for the weighted bound."""
import json, sys
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
ROOT=Path(__file__).resolve().parents[2]


def check(G):
    nodes=list(G.nodes()); idx={v:i for i,v in enumerate(nodes)}; n=len(nodes)
    deg=np.array([G.degree(v) for v in nodes],float)
    if n==0 or deg.min()<2 or not np.any(deg==2): return None
    a=deg/(deg-1); b=(deg-1)/deg
    edges=[(idx[u],idx[v]) for u,v in G.edges()]
    rows=[]; cols=[]; vals=[]; rhs=[]
    for k,(i,j) in enumerate(edges):
        rows += [k,k]; cols += [i,j]; vals += [1.0,1.0]; rhs.append(1.0)
    A=coo_matrix((vals,(rows,cols)),shape=(len(edges),n)).tocsr()
    res=linprog(-a,A_ub=A,b_ub=np.array(rhs),bounds=list(zip(np.zeros(n),b)),method="highs")
    opt=-res.fun; half=float(np.sum(a/2))
    return opt-half


if __name__=="__main__":
    bad=[]; total=0; maxdiff=-1e9; witness=None
    for G in nx.graph_atlas_g():
        r=check(G)
        if r is None: continue
        total+=1
        if r>maxdiff: maxdiff=r; witness=G
        if r>1e-8: bad.append((G,r))
    out={"graphs":total,"counterexamples":len(bad),"maxdiff":maxdiff,
         "witness_edges":list(witness.edges()) if witness else None,
         "witness_degrees":sorted(dict(witness.degree()).values()) if witness else None}
    p=ROOT/"decycling_results/finiten/r2496_theta_atlas_check.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
