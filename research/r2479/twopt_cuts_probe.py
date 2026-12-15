# -*- coding: utf-8 -*-
"""Correct cutting-plane probe for ownership LP plus 2-pseudotree cover cuts."""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.finiten.r1289c_entropy_lp import ownership_x


def is_2pt(n,edges,subset,adj):
    mask=np.zeros(n,dtype=bool);mask[list(subset)]=True
    seen=np.zeros(n,dtype=bool)
    for s in subset:
        if seen[s]:continue
        stack=[s];seen[s]=True;comp=[]
        while stack:
            v=stack.pop();comp.append(v)
            for w in adj[v]:
                if mask[w] and not seen[w]:seen[w]=True;stack.append(w)
        vs=set(comp);twice=sum(len(adj[v]&vs) for v in comp);e=twice//2
        if e>=len(comp)+1:return True
    return False


def generate_cuts(n,edges,x,seed,max_new=4000):
    rng=np.random.default_rng(seed)
    adj=[set() for _ in range(n)]
    for a,b in edges:adj[int(a)].add(int(b));adj[int(b)].add(int(a))
    z=1-x;cuts={}
    def consider(sub):
        sub=tuple(sorted(set(int(v) for v in sub)))
        if len(sub)<4 or sub in cuts:return
        if not is_2pt(n,edges,sub,adj):return
        viol=len(sub)-1-sum(x[v] for v in sub)
        if viol>1e-7:cuts[sub]=viol
    frac=np.flatnonzero((x>1e-7)&(x<1-1e-7))
    floor=np.flatnonzero(x>=1-1e-7)
    # High-x induced cores.
    for tau in (0.0,0.1,0.25,0.5,0.75,0.9,0.99):
        allowed=x>=tau
        aset=set(np.flatnonzero(allowed).tolist())
        for threshold in (2,3,4,5,6,8,10):
            deg=np.array([len(adj[v]&aset) for v in range(n)])
            alive=allowed.copy();stack=[int(v) for v in np.flatnonzero(alive) if deg[v]<threshold]
            while stack:
                v=stack.pop()
                if not alive[v]:continue
                alive[v]=False
                for w in adj[v]:
                    if alive[w]:
                        deg[w]-=1
                        if deg[w]<threshold:stack.append(w)
            seen=np.zeros(n,dtype=bool)
            for s in np.flatnonzero(alive):
                if seen[s]:continue
                stack=[int(s)];seen[s]=True;comp=[]
                while stack:
                    v=stack.pop();comp.append(v)
                    for w in adj[v]:
                        if alive[w] and not seen[w]:seen[w]=True;stack.append(w)
                consider(comp)
    # Weighted random growth from fractional and floor seeds.
    seeds=np.concatenate([frac,floor])
    if len(seeds)==0:seeds=np.arange(n)
    for _ in range(max_new*4):
        sv=int(rng.choice(seeds));chosen={sv};boundary=set(adj[sv])
        target=int(rng.integers(5,min(n,160)+1))
        while len(chosen)<target and boundary:
            cand=list(boundary);links=np.array([len(adj[v]&chosen) for v in cand])
            score=(links-0.25)/np.maximum(z[cand],1e-5)
            mx=score.max();near=[v for v,s in zip(cand,score) if s>=mx-1e-12]
            v=int(rng.choice(near));chosen.add(v);boundary.discard(v);boundary.update(adj[v]-chosen)
        consider(chosen)
        if len(cuts)>=max_new:break
    return sorted(cuts, key=lambda s:-cuts[s])


def solve(n,edges,cuts):
    m=len(edges);nv=n+2*m;rows=[];cols=[];data=[];rhs=[]
    def add(ent,b):
        r=len(rhs)
        for c,v in ent:rows.append(r);cols.append(c);data.append(float(v))
        rhs.append(float(b))
    for k,(a,b) in enumerate(edges):
        a=int(a);b=int(b);w0=n+2*k;w1=w0+1
        add([(a,1),(b,1),(w0,-1),(w1,-1)],1);add([(w0,1),(a,-1)],0);add([(w1,1),(b,-1)],0)
    for v in range(n):
        ent=[(v,-1)]
        for k,(a,b) in enumerate(edges):
            if int(a)==v:ent.append((n+2*k,1))
            elif int(b)==v:ent.append((n+2*k+1,1))
        add(ent,0)
    for sub in cuts:add([(v,1) for v in sub],len(sub)-1)
    A=coo_matrix((data,(rows,cols)),shape=(len(rhs),nv)).tocsr();c=np.zeros(nv);c[:n]=-1
    return linprog(c,A_ub=A,b_ub=np.array(rhs),bounds=[(0,1)]*n+[(0,None)]*(2*m),method="highs")


def main():
    rng=np.random.default_rng(24795);out=[]
    for n in (200,500,1000,2000):
        edges=sample_er(n,3.0,rng);all_cuts=set();t0=time.time();rounds=[]
        res=solve(n,edges,[])
        for it in range(10):
            x=res.x[:n];new=generate_cuts(n,edges,x,247950+it,max_new=3000)
            before=len(all_cuts);all_cuts.update(new)
            viol=sum(1 for sub in all_cuts if sum(x[v] for v in sub)<len(sub)-1-1e-7)
            rounds.append({"round":it,"new":len(all_cuts)-before,"total":len(all_cuts),"violated":viol,"K_lp":float(-res.fun)})
            if len(all_cuts)==before:break
            res=solve(n,edges,sorted(all_cuts))
        row={"n":n,"m":int(len(edges)),"success":bool(res.success),"cuts":len(all_cuts),
             "K_lp":float(-res.fun),"K_lp_n":float(-res.fun/n),"E0_lb_n":float(1+res.fun/n),
             "rounds":rounds,"sec":time.time()-t0}
        out.append(row);print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2479_twopt_cuts_probe.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":main()
