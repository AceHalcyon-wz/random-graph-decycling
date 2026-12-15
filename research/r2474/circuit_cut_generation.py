# -*- coding: utf-8 -*-
"""True-circuit LP cut generation and floor-set construction."""
import json
import sys
import time
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er


def is_pf_mask(n,edges,mask):
    parent=list(range(n))
    def find(a):
        while parent[a]!=a:
            parent[a]=parent[parent[a]]; a=parent[a]
        return a
    vc=[0]*n; ec=[0]*n
    for v in range(n):
        if mask>>v&1: vc[v]=1
    for a,b in edges:
        a=int(a); b=int(b)
        if not (mask>>a&1 and mask>>b&1): continue
        ra,rb=find(a),find(b)
        if ra==rb: ec[ra]+=1
        else:
            parent[rb]=ra; vc[ra]+=vc[rb]; ec[ra]+=ec[rb]+1
    return all(vc[i]==0 or ec[i]<=vc[i] for i in range(n))


def minimize_circuit(n,edges,mask,rng):
    S=set(i for i in range(n) if mask>>i&1)
    if is_pf_mask(n,edges,sum(1<<i for i in S)): return None
    verts=list(S); rng.shuffle(verts)
    for v in verts:
        if v not in S: continue
        T=S-{v}
        if not T: continue
        # Keep only if the remaining induced graph is connected and non-pf.
        tm=sum(1<<i for i in T)
        if is_pf_mask(n,edges,tm): continue
        start=next(iter(T)); seen={start}; stack=[start]
        while stack:
            x=stack.pop()
            for a,b in edges:
                if a==x and b in T and b not in seen: seen.add(b); stack.append(b)
                elif b==x and a in T and a not in seen: seen.add(a); stack.append(a)
        if seen==T: S=T
    return sum(1<<i for i in S)


def random_circuits(n,edges,w,rng,trials=4000):
    adj=[[] for _ in range(n)]
    for a,b in edges:
        a=int(a); b=int(b); adj[a].append(b); adj[b].append(a)
    starts=sorted(range(n),key=lambda v:w[v])[:max(20,n//3)]
    found={}
    for t in range(trials):
        root=int(rng.choice(starts))
        S={root}; boundary=set(adj[root])
        while boundary and len(S)<min(n,40):
            # Bias toward low weight but retain randomness.
            cand=sorted(boundary,key=lambda v:w[v]+rng.random()*0.35)[:5]
            v=int(rng.choice(cand))
            S.add(v); boundary.discard(v)
            boundary.update(u for u in adj[v] if u not in S)
            mask=sum(1<<i for i in S)
            if not is_pf_mask(n,edges,mask):
                c=minimize_circuit(n,edges,mask,rng)
                if c is not None:
                    wt=sum(w[i] for i in range(n) if c>>i&1)
                    if wt<1-1e-8: found[c]=wt
                break
    return found


def solve_lp(n,edges,cuts):
    rows=[]; cols=[]; vals=[]; b=[]; r=0
    for mask in cuts:
        vs=[i for i in range(n) if mask>>i&1]
        rows += [r]*len(vs); cols += vs; vals += [1.0]*len(vs); b.append(float(len(vs)-1)); r+=1
    A=coo_matrix((vals,(rows,cols)),shape=(r,n)).tocsr()
    res=linprog(-np.ones(n),A_ub=A,b_ub=np.array(b),bounds=[(0,1)]*n,method="highs")
    assert res.success
    return -res.fun,res.x


def extend_floor(n,edges,x):
    adj=[[] for _ in range(n)]
    for a,b in edges:
        a=int(a); b=int(b); adj[a].append(b); adj[b].append(a)
    parent=list(range(n)); size=[1]*n; excess=[-1]*n; kept=np.zeros(n,dtype=bool)
    def find(a):
        while parent[a]!=a:
            parent[a]=parent[parent[a]]; a=parent[a]
        return a
    for v in np.flatnonzero(x>=1-1e-7):
        v=int(v); kept[v]=True; roots=[find(w) for w in adj[v] if kept[w]]
        for q in set(roots):
            a,b=find(v),q
            if a==b: continue
            if size[a]<size[b]: a,b=b,a
            parent[b]=a; size[a]+=size[b]; excess[a]+=excess[b]
        excess[find(v)]+=len(roots)
    frac=np.flatnonzero((x>1e-7)&(x<1-1e-7))
    for v in frac[np.argsort(-x[frac])]:
        v=int(v); roots=[find(w) for w in adj[v] if kept[w]]
        r=len(roots); uniq=set(roots); z=sum(excess[q]==0 for q in uniq)
        if r-len(uniq)+z<=1:
            kept[v]=True
            for q in uniq:
                a,b=find(v),q
                if a==b: continue
                if size[a]<size[b]: a,b=b,a
                parent[b]=a; size[a]+=size[b]; excess[a]+=excess[b]
            excess[find(v)]+=r
    return int(kept.sum())


def main():
    rng=np.random.default_rng(24740)
    out=[]
    for n in (200,400,800):
        edges=sample_er(n,3.0,rng); u,v=edges[:,0],edges[:,1]
        cuts=set(); rounds=[]; t0=time.time()
        for it in range(12):
            lp,x=solve_lp(n,edges,cuts)
            found=random_circuits(n,edges,1-x,rng,trials=2500)
            new={c:wt for c,wt in found.items() if c not in cuts}
            if not new:
                rounds.append({"round":it,"lp":lp,"cuts":len(cuts),"new":0,"min_weight":min(found.values()) if found else None}); break
            cuts.update(new)
            rounds.append({"round":it,"lp":lp,"cuts":len(cuts),"new":len(new),"min_weight":min(new.values())})
        K=extend_floor(n,edges,x)
        row={"n":n,"m":int(len(edges)),"lp":lp,"lp_n":lp/n,"cuts":len(cuts),"K":K,"K_n":K/n,
             "E0_n":1-K/n,"rounds":rounds,"sec":time.time()-t0}
        out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2474_circuit_cut_generation.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
