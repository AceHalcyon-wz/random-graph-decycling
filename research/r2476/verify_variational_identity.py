# -*- coding: utf-8 -*-
"""Exact gate for the excess-potential variational identity."""
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast
from research.r2472.lp_floor_extend import sample_er
from research.r2476.check_psi_submodularity import psi
from research.r2476.submodular_retention_small import stats


def min_bound(n,edges,use_psi=True):
    best=10**9
    for mask in range(1<<n):
        val=n-mask.bit_count()+(psi(n,edges,mask) if use_psi else stats(n,edges,mask)[0]-(n-mask.bit_count()))
        # For the r/2 control, stats returns F directly.
        if not use_psi: val=stats(n,edges,mask)[0]
        best=min(best,val)
    return best


def main():
    checked=0; bad=[]
    for G in nx.graph_atlas_g():
        n=G.number_of_nodes()
        if n==0 or not nx.is_connected(G): continue
        edges=list(G.edges()); E0=e0_fast(n,edges); val=min_bound(n,edges,True); checked+=1
        if val!=E0: bad.append({"n":n,"edges":edges,"E0":E0,"minFpsi":val})
    rng=np.random.default_rng(24770)
    for n in (8,10,12,14):
        for rep in range(20):
            edges=sample_er(n,3.0,rng); E0=e0_fast(n,edges); val=min_bound(n,edges,True); checked+=1
            if val!=E0: bad.append({"n":n,"edges":edges.tolist(),"E0":E0,"minFpsi":val})
    # Control: path of three triangles has E0=1, exact Psi bound 1, but r/2 bound 3/2.
    S=nx.Graph(); S.add_edges_from([(0,1),(1,2),(2,0)]); att=2; v=3
    for i in range(2):
        S.add_edge(att,v); S.add_edges_from([(v,v+1),(v+1,v+2),(v+2,v)]); att=v+2; v+=3
    n=S.number_of_nodes(); edges=list(S.edges())
    ctrl={"n":n,"E0":e0_fast(n,edges),"minFpsi":min_bound(n,edges,True),"minFr2":min_bound(n,edges,False)}
    out={"checked":checked,"bad":bad,"control":ctrl}
    p=ROOT/"decycling_results/finiten/r2476_variational_identity_gate.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)
    assert not bad and ctrl["minFpsi"]==ctrl["E0"] and ctrl["minFr2"]>ctrl["E0"]


if __name__=="__main__": main()
