# -*- coding: utf-8 -*-
"""Exact atlas comparison of the vertex density LP."""
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast


def density_lp_exact(n,edges):
    m=len(edges); nv=n+m
    c=np.zeros(nv); c[:n]=-1
    rows=[]; cols=[]; vals=[]; b=[]; r=0
    for ei,(a,bb) in enumerate(edges):
        a=int(a); bb=int(bb); z=n+ei
        rows += [r,r]; cols += [z,a]; vals += [1,-1]; b.append(0); r+=1
        rows += [r,r]; cols += [z,bb]; vals += [1,-1]; b.append(0); r+=1
        rows += [r,r,r]; cols += [z,a,bb]; vals += [-1,1,1]; b.append(1); r+=1
    for mask in range(1,1<<n):
        vs=[i for i in range(n) if mask>>i&1]; vset=set(vs)
        es=[ei for ei,(a,bb) in enumerate(edges) if int(a) in vset and int(bb) in vset]
        rows += [r]*(len(vs)+len(es)); cols += vs+[n+ei for ei in es]; vals += [-1.0]*len(vs)+[1.0]*len(es); b.append(0); r+=1
    A=coo_matrix((vals,(rows,cols)),shape=(r,nv)).tocsr()
    res=linprog(c,A_ub=A,b_ub=np.array(b),bounds=[(0,1)]*nv,method="highs")
    assert res.success
    return -res.fun,res.x[:n]


def main():
    checked=0; bad=[]; maxgap=0.0
    for G in nx.graph_atlas_g():
        n=G.number_of_nodes()
        if n==0 or not nx.is_connected(G): continue
        edges=list(G.edges()); K=n-e0_fast(n,edges); lp,x=density_lp_exact(n,edges); gap=lp-K; maxgap=max(maxgap,gap); checked+=1
        if gap>1e-7:
            bad.append({"n":n,"edges":edges,"K":K,"lp":lp,"gap":gap,"x":x.tolist()})
    out={"checked":checked,"max_gap":maxgap,"bad":bad[:10]}
    p=ROOT/"decycling_results/finiten/r2477_density_lp_atlas.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__=="__main__": main()
