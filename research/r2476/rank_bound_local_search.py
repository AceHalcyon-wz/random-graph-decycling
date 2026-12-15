# -*- coding: utf-8 -*-
"""Local search for the block cycle-rank retention bound."""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er


def rank_cost(n,edges,mask):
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
    cost=n-mask.bit_count()
    for i in range(n):
        if parent[i]==i and vc[i]:
            r=ec[i]-vc[i]+1
            cost+=r//2
    return cost


def initial_masks(n,edges):
    deg=[0]*n
    for a,b in edges: deg[int(a)]+=1; deg[int(b)]+=1
    out=[(1<<n)-1,0]
    for L in range(3,9):
        for t in (0.0,0.25,0.5,0.75,1.0):
            mask=0
            for v in range(n):
                if deg[v]<L or (deg[v]==L and t>=1): mask|=1<<v
            out.append(mask)
    return out


def search(n,edges,steps=80000,seed=1):
    rng=np.random.default_rng(seed)
    deg=[0]*n
    for a,b in edges: deg[int(a)]+=1; deg[int(b)]+=1
    starts=initial_masks(n,edges)
    scored=sorted((rank_cost(n,edges,m),m) for m in starts)
    best_cost,best_mask=scored[0]
    cur_cost,cur_mask=best_cost,best_mask
    cache={cur_mask:cur_cost}
    for it in range(steps):
        # Mostly toggle high-degree vertices, sometimes any vertex.
        if rng.random()<0.75:
            v=int(rng.choice(np.argsort(deg)[-max(10,n//4):]))
        else:
            v=int(rng.integers(n))
        new_mask=cur_mask^(1<<v)
        new_cost=cache.get(new_mask)
        if new_cost is None:
            new_cost=rank_cost(n,edges,new_mask); cache[new_mask]=new_cost
        temp=max(0.05,2.0*(1-it/steps))
        delta=new_cost-cur_cost
        if delta<=0 or rng.random()<math.exp(-delta/temp):
            cur_cost,cur_mask=new_cost,new_mask
        if cur_cost<best_cost:
            best_cost,best_mask=cur_cost,cur_mask
    return best_cost,best_mask,len(cache)


def main():
    rng=np.random.default_rng(24760)
    out=[]
    for n in (200,400):
        edges=sample_er(n,3.0,rng)
        t0=time.time(); best,mask,cache=search(n,edges,steps=60000,seed=24761)
        row={"n":n,"m":int(len(edges)),"best":best,"frac":best/n,"cache":cache,"sec":time.time()-t0}
        out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2476_rank_bound_local_search.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
