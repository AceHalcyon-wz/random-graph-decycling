# -*- coding: utf-8 -*-
import random, math
rng=random.Random(23)
n,d,k=6,4,4
def sample():
    stubs=[v for v in range(n) for _ in range(d)]
    rng.shuffle(stubs)
    A=[[0]*n for _ in range(n)]
    for i in range(0,len(stubs),2):
        u,v=stubs[i],stubs[i+1]
        if u==v: A[u][u]+=1   # loop contributes ONE edge but uses 2 stubs
        else: A[u][v]+=1; A[v][u]+=1
    return A
def mults(A,u,v):
    return A[u][u] if u==v else A[u][v]
G=300000
h4=0; htri=0; Lc=[0]*8; tot=0
for _ in range(G):
    A=sample()
    T=[0,1,2,3]
    # exact C4 with no loops
    ok=(mults(A,0,1)==1 and mults(A,1,2)==1 and mults(A,2,3)==1 and mults(A,0,3)==1
        and mults(A,0,2)==0 and mults(A,1,3)==0
        and all(mults(A,u,u)==0 for u in T))
    if ok: h4+=1
    # exact triangle 012 + pendant 3 attached to 0 (no loops)
    ok2=(mults(A,0,1)==1 and mults(A,1,2)==1 and mults(A,0,2)==1 and mults(A,0,3)==1
        and mults(A,1,3)==0 and mults(A,2,3)==0
        and all(mults(A,u,u)==0 for u in T))
    if ok2: htri+=1
    # per-L: proper unicyclic connected A on 4 vertices with simple cycle length L
    # A = {0,1,2,3}: check connected, e=v=4, exactly one cycle (simple, length>=3), no loops
    sub=T
    es=0; deg=[0]*4; bad=False
    for i in range(4):
        u=sub[i]
        if mults(A,u,u)>0: bad=True
        for j in range(i+1,4):
            w=sub[j]; m=mults(A,u,w)
            if m>1: bad=True
            es+=m
            if m==1: deg[i]+=1; deg[j]+=1
    if (not bad) and es==4:
        # connected?
        par=list(range(4))
        def f(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for i in range(4):
            for j in range(i+1,4):
                if mults(A,sub[i],sub[j])==1:
                    a,b=f(i),f(j)
                    if a!=b: par[a]=b
        if len({f(i) for i in range(4)})==1:
            cyc=sum(deg)
            Lc[4]+=1
print('P(exact C4, no loops)=%.6e  formula 2.644e-3'%(h4/G))
print('P(triangle+pendant at 0, no loops)=%.6e  formula 1.7628e-3'%(htri/G))
print('counts L=4 with loops/double excluded: %.6e'%(Lc[4]/G))
