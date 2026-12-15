# -*- coding: utf-8 -*-
"""Lovasz-extension cutting-plane minimization of the retention bound."""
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


def rank_r(n,edges,mask):
    parent=list(range(n)); size=[1]*n; vc=[0]*n; ec=[0]*n
    def find(a):
        while parent[a]!=a:
            parent[a]=parent[parent[a]]; a=parent[a]
        return a
    for v in range(n):
        if mask>>v&1: vc[v]=1
    m=0
    for a,b in edges:
        a=int(a); b=int(b)
        if not (mask>>a&1 and mask>>b&1): continue
        m+=1; ra,rb=find(a),find(b)
        if ra==rb: ec[ra]+=1
        else:
            if size[ra]<size[rb]: ra,rb=rb,ra
            parent[rb]=ra; size[ra]+=size[rb]; vc[ra]+=vc[rb]; ec[ra]+=ec[rb]+1
    r=0
    for i in range(n):
        if parent[i]==i and vc[i]: r+=ec[i]-vc[i]+1
    return r


def make_oracle(n,edges):
    cache={}
    def F(mask):
        if mask not in cache: cache[mask]=n-mask.bit_count()+rank_r(n,edges,mask)/2
        return cache[mask]
    return F,cache


def lovasz(F,x):
    order=sorted(range(len(x)),key=lambda v:(-x[v],v))
    vals=[F(0)]; masks=[0]; mask=0; prev=1.0; total=0.0
    for v in order:
        mask|=1<<v; fv=F(mask); vals.append(fv); masks.append(mask)
        total+=(prev-x[v])*vals[-2]; prev=x[v]
    total+=prev*vals[-1]
    g=np.zeros(len(x))
    for i,v in enumerate(order,1): g[v]=vals[i]-vals[i-1]
    return total,g,masks,vals


def minimize(n,edges,max_iter=300,tol=1e-7):
    F,cache=make_oracle(n,edges)
    cuts=[]
    for x0 in (np.zeros(n),np.ones(n)):
        val,g,_,_=lovasz(F,x0)
        cuts.append((val-float(g@x0),g))
    best=(F((1<<n)-1),(1<<n)-1)
    lower=-1e100
    for it in range(max_iter):
        rows=[]; cols=[]; vals=[]; b=[]
        for r,(const,g) in enumerate(cuts):
            # t >= const + g.x  =>  -t + g.x <= -const
            rows.append(r); cols.append(n); vals.append(-1.0)
            nz=np.flatnonzero(np.abs(g)>1e-15)
            for v in nz:
                rows.append(r); cols.append(int(v)); vals.append(float(g[v]))
            b.append(-const)
        A=coo_matrix((vals,(rows,cols)),shape=(len(cuts),n+1)).tocsr()
        c=np.zeros(n+1); c[n]=1.0
        res=linprog(c,A_ub=A,b_ub=np.array(b),bounds=[(0,1)]*n+[(0,None)],method="highs")
        if not res.success: raise RuntimeError(res.message)
        x=res.x[:n]; lower=res.x[n]
        val,g,masks,valsF=lovasz(F,x)
        for th in np.unique(np.r_[0,x,1]):
            mask=sum(1<<v for v in range(n) if x[v]>=th-1e-12)
            fv=F(mask)
            if fv<best[0]: best=(fv,mask)
        order=sorted(range(n),key=lambda v:(-x[v],v))
        mask=0
        for v in order:
            mask|=1<<v; fv=F(mask)
            if fv<best[0]: best=(fv,mask)
        if best[0]-lower<=tol:
            break
        cuts.append((val-float(g@x),g))
    return best,lower,it+1,len(cache)


def main():
    rng=np.random.default_rng(24765)
    out=[]
    for n in (30,60,100):
        edges=sample_er(n,3.0,rng); t0=time.time()
        best,lower,it,cache=minimize(n,edges,max_iter=200)
        row={"n":n,"best":best[0],"lower":lower,"gap":best[0]-lower,"it":it,"cache":cache,"sec":time.time()-t0}
        out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2476_submodular_min_lovasz.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__": main()
