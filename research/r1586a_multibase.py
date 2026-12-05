
# -*- coding: utf-8 -*-
# R1586: shape theorem base cases extended to multigraphs (ordered sgn, level 4)
import itertools, collections
def labels(n, edges, mask):
    par=list(range(n))
    def f(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if mask>>i & 1:
            a,b=f(u),f(v)
            if a!=b: par[a]=b
    mp={}; out=[0]*n
    for i in range(n):
        r=f(i)
        if r not in mp: mp[r]=len(mp)
        out[i]=mp[r]
    return out
def sgn(tA,tB):
    if tA==(0,1,2) and tB==(0,0,0): return 1
    if (tA,tB) in (((0,1,1),(0,0,1)), ((0,1,1),(0,1,0)), ((0,0,1),(0,1,0))): return -1
    return 0
def Sboth(n,edges):
    m=len(edges); u=v=0
    for mask in range(1<<m):
        labA=labels(n,edges,mask)
        if len(set(labA))!=n-bin(mask).count('1'): continue
        comp=((1<<m)-1)^mask
        labB=labels(n,edges,comp)
        if len(set(labB))!=n-bin(comp).count('1'): continue
        t=sgn((labA[0],labA[1],labA[2]),(labB[0],labB[1],labB[2]))
        if t==0: continue
        cA=len(set(labA)); cB=len(set(labB))
        if (cA,cB)==(3,1): u+=t
        elif (cA,cB)==(2,2): v+=t
    return u,v
def multigraphs(n, m, maxmult=2):
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    out=[]
    def rec(idx, chosen):
        if len(chosen)==m: out.append(tuple(chosen)); return
        if idx>=len(allE): return
        for k in range(0, maxmult+1):
            if len(chosen)+k>m: break
            rec(idx+1, chosen+[allE[idx]]*k)
    rec(0,[])
    return out
res=collections.Counter(); bad=[]
for (n,m) in [(4,4),(5,6)]:
    gs=multigraphs(n,m,2)
    ok=0; tot=0
    for E in gs:
        u,v=Sboth(n,list(E)); tot+=1
        if u+v==0: ok+=1
        else: bad.append((n,m,E,(u,v)))
    print('n,m',n,m,'graphs',tot,'shape',ok)
# random n=6 m=8 multigraphs
import random
random.seed(777)
allE=[(i,j) for i in range(6) for j in range(i+1,6)]
tot=0; ok=0
for _ in range(300):
    E=[random.choice(allE) for _ in range(8)]
    u,v=Sboth(6,E); tot+=1
    if u+v==0: ok+=1
    else: bad.append((6,8,tuple(E),(u,v)))
print('n=6 m=8 multigraph random 300 shape',ok,'/',tot)
for b in bad[:5]: print('BAD',b)
