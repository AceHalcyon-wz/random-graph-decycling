# -*- coding: utf-8 -*-
import itertools, random, math, json
from fractions import Fraction
from math import factorial, comb, lgamma, log

def sample_cm(n,d,rng,swaps=0):
    stubs=[]
    for v in range(n):
        for _ in range(d): stubs.append(v)
    rng.shuffle(stubs)
    E=[]
    for i in range(0,len(stubs),2): E.append((stubs[i],stubs[i+1]))
    return E

def adj_of(n,E):
    A=[[0]*n for _ in range(n)]
    for u,v in E:
        if u==v: A[u][u]+=2
        else: A[u][v]+=1; A[v][u]+=1
    return A

def comp_stats(adj,nodes):
    nodes=set(nodes); seen=set(); out=[]
    for v in nodes:
        if v in seen: continue
        stack=[v]; seen.add(v); vs=[]
        while stack:
            x=stack.pop(); vs.append(x)
            for y in nodes:
                if y not in seen and adj[x][y]: seen.add(y); stack.append(y)
        e=sum(adj[x][y] for i,x in enumerate(vs) for y in vs[i+1:])
        out.append((len(vs),e,vs))
    return out

def cycle_len_of(adj,vs):
    # for a unicyclic component, cycle length = v - (#vertices not on cycle) ; peel leaves (deg 1)
    vs=set(vs)
    deg={v:sum(1 for y in vs if adj[v][y]) for v in vs}
    # multigraph degrees: self-loop counted twice
    for v in vs:
        if adj[v][v]: deg[v]+=adj[v][v]//2*0
    removed=0
    changed=True
    while changed:
        changed=False
        for v in list(vs):
            if v in vs and deg[v]==1:
                vs.discard(v); removed+=1; changed=True
                for y in list(vs): 
                    if adj[v][y]: deg[y]-=adj[v][y]
    return len(vs), removed, vs  # cycle vertices count

def mc(n,d,G,seed=1):
    rng=random.Random(seed)
    k=n*d//(2*d-2)
    subs=[tuple(c) for c in itertools.combinations(range(n),k)]
    tot=0.0; conn=0.0; perL={}
    Xs=[]
    for g in range(G):
        E=sample_cm(n,d,rng); adj=adj_of(n,E)
        cnt=0; cc=0; pl={}
        for A in subs:
            B=[v for v in range(n) if v not in A]
            okB=all(adj[u][v]==0 for i,u in enumerate(B) for v in B[i+1:])
            if not okB: continue
            st=comp_stats(adj,A)
            if all(e==nv for nv,e,_ in st):
                cnt+=1
                if len(st)==1:
                    cc+=1
                    cyc,rem,_=cycle_len_of(adj,st[0][2])
                    pl[cyc]=pl.get(cyc,0)+1
        tot+=cnt; conn+=cc
        for L,v in pl.items(): perL[L]=perL.get(L,0)+v/G
        Xs.append(cnt)
    return tot/G, conn/G, {L:perL[L] for L in sorted(perL)}, k, Xs

for (n,d,G) in [(6,4,40000),(8,3,40000)]:
    m,c,pl,k,Xs=mc(n,d,G,seed=7)
    print('n=%d d=%d k=%d  MC E X_pf=%.4f  connected=%.4f  per-L=%s'%(n,d,k,m,c,{L:round(v,4) for L,v in pl.items()}))
