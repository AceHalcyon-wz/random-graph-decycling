# -*- coding: utf-8 -*-
"""Vertex-only density LP for induced pseudoforests."""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2477.density_lp import separate,small_cuts


def solve(n,edges,cuts):
    m=len(edges); nv=n+m
    c=np.zeros(nv); c[:n]=-1
    rows=[]; cols=[]; vals=[]; b=[]; r=0
    for ei,(a,bb) in enumerate(edges):
        a=int(a); bb=int(bb); z=n+ei
        rows += [r,r]; cols += [z,a]; vals += [1,-1]; b.append(0); r+=1
        rows += [r,r]; cols += [z,bb]; vals += [1,-1]; b.append(0); r+=1
        rows += [r,r,r]; cols += [z,a,bb]; vals += [-1,1,1]; b.append(1); r+=1
    for mask in cuts:
        vs=[i for i in range(n) if mask>>i&1]; vset=set(vs)
        es=[ei for ei,(a,bb) in enumerate(edges) if int(a) in vset and int(bb) in vset]
        rows += [r]*(len(vs)+len(es)); cols += vs+[n+ei for ei in es]; vals += [-1.0]*len(vs)+[1.0]*len(es); b.append(0); r+=1
    A=coo_matrix((vals,(rows,cols)),shape=(r,nv)).tocsr()
    res=linprog(c,A_ub=A,b_ub=np.array(b),bounds=[(0,1)]*nv,method="highs")
    assert res.success,res.message
    return -res.fun,res.x[:n],res.x[n:]


def main():
    rng=np.random.default_rng(24771); out=[]
    for n in (100,200,400,800):
        edges=sample_er(n,3.0,rng); cuts=small_cuts(n,edges,6); rounds=[]; t0=time.time()
        for it in range(40):
            lp,x,z=solve(n,edges,cuts); val,mask=separate(n,edges,x,z)
            if val<=1e-7:
                rounds.append({"round":it,"lp":lp,"new":0,"max_violation":val}); break
            cuts.add(mask); rounds.append({"round":it,"lp":lp,"new":1,"max_violation":val,"mask":mask,"size":mask.bit_count()})
        row={"n":n,"m":int(len(edges)),"lp":lp,"K_ub":lp/n,"E0_lb":1-lp/n,"cuts":len(cuts),"rounds":rounds,"sec":time.time()-t0}
        out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2477_vertex_density_lp.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__": main()
