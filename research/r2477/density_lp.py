# -*- coding: utf-8 -*-
"""Density LP relaxation of the excess-potential variational problem."""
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


def solve_density_lp(n,edges,cuts):
    m=len(edges); nv=n+2*m
    c=np.zeros(nv); c[:n]=-1; c[n+m:]=1
    rows=[]; cols=[]; vals=[]; b=[]; r=0
    for ei,(a,bb) in enumerate(edges):
        a=int(a); bb=int(bb); z=n+ei; y=n+m+ei
        # z <= x_a, z <= x_b
        rows += [r,r]; cols += [z,a]; vals += [1,-1]; b.append(0); r+=1
        rows += [r,r]; cols += [z,bb]; vals += [1,-1]; b.append(0); r+=1
        # z+y >= x_a+x_b-1
        rows += [r,r,r,r]; cols += [z,y,a,bb]; vals += [1,1,-1,-1]; b.append(1); r+=1
    for mask in cuts:
        vs=[i for i in range(n) if mask>>i&1]; vset=set(vs)
        es=[ei for ei,(a,bb) in enumerate(edges) if int(a) in vset and int(bb) in vset]
        rows += [r]*(len(vs)+len(es)); cols += vs+[n+ei for ei in es]; vals += [-1.0]*len(vs)+[1.0]*len(es); b.append(0); r+=1
    A=coo_matrix((vals,(rows,cols)),shape=(r,nv)).tocsr()
    res=linprog(c,A_ub=A,b_ub=np.array(b),bounds=[(0,1)]*nv,method="highs")
    assert res.success, res.message
    return -res.fun,res.x[:n],res.x[n:n+m]


def separate(n,edges,x,z):
    adj=[[] for _ in range(n)]
    for ei,(a,b) in enumerate(edges):
        a=int(a); b=int(b); adj[a].append((b,ei)); adj[b].append((a,ei))
    # Peeling from the full set.  delta[v] is the change in
    # sum(x)-sum(z) when v is deleted from the current induced subgraph.
    import heapq
    alive=np.ones(n,dtype=bool)
    delta=np.array([sum(z[ei] for _,ei in adj[v])-x[v] for v in range(n)],dtype=float)
    total=float(x.sum()-z.sum()); best=(-total,(1<<n)-1)
    heap=[(float(delta[v]),v) for v in range(n)]; heapq.heapify(heap)
    mask=(1<<n)-1
    while heap:
        d,v=heapq.heappop(heap)
        if not alive[v] or abs(d-delta[v])>1e-9: continue
        alive[v]=False; mask^=1<<v; total+=d
        val=-total
        if val>best[0]+1e-9: best=(val,mask)
        for w,ei in adj[v]:
            if alive[w]:
                delta[w]-=z[ei]
                heapq.heappush(heap,(float(delta[w]),w))
    # Single-source positive growth for sum(z)-sum(x).
    best2=best
    for root in range(n):
        S={root}; boundary=set(w for w,_ in adj[root]); val=-x[root]
        while boundary:
            candidates=[]
            for v in boundary:
                gain=sum(z[ei] for w,ei in adj[v] if w in S)-x[v]
                candidates.append((gain,v))
            gain,v=max(candidates)
            if gain<=0: break
            S.add(v); boundary.discard(v); boundary.update(w for w,_ in adj[v] if w not in S); val+=gain
            mask2=sum(1<<w for w in S)
            if val>best2[0]+1e-9: best2=(val,mask2)
    return best2


def small_cuts(n,edges,R=6):
    adj=[set() for _ in range(n)]
    for a,b in edges: adj[int(a)].add(int(b)); adj[int(b)].add(int(a))
    seen=set(); out=set()
    for root in range(n):
        stack=[(root,1<<root)]
        while stack:
            v,mask=stack.pop()
            if mask in seen: continue
            seen.add(mask)
            if mask.bit_count()>=2: out.add(mask)
            if mask.bit_count()>=R: continue
            for w in adj[v]:
                if not mask>>w&1: stack.append((w,mask|1<<w))
    return out


def main():
    rng=np.random.default_rng(24770)
    out=[]
    for n in (200,400,800):
        edges=sample_er(n,3.0,rng); cuts=small_cuts(n,edges,6); rounds=[]; t0=time.time()
        for it in range(30):
            lp,x,z=solve_density_lp(n,edges,cuts)
            val,mask=separate(n,edges,x,z)
            if val<=1e-7:
                rounds.append({"round":it,"lp":lp,"new":0,"max_violation":val}); break
            cuts.add(mask)
            rounds.append({"round":it,"lp":lp,"new":1,"max_violation":val,"mask":mask,"size":mask.bit_count()})
        row={"n":n,"m":int(len(edges)),"lp":lp,"E0_lb":lp/n,"cuts":len(cuts),"rounds":rounds,"sec":time.time()-t0}
        out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2477_density_lp.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__": main()
