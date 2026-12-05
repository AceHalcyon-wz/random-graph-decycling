
# -*- coding: utf-8 -*-
# R1587: EXHAUSTIVE shape check at n=6, m=8 (all C(15,8)=6435 simple graphs)
import itertools, collections
def sgn(tA,tB):
    if tA==(0,1,2) and tB==(0,0,0): return 1
    if (tA,tB) in (((0,1,1),(0,0,1)), ((0,1,1),(0,1,0)), ((0,0,1),(0,1,0))): return -1
    return 0
def Sboth(n,edges):
    m=len(edges); u=v=0; F=(1<<m)-1
    for mask in range(1<<m):
        par=list(range(n))
        def f(a):
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            return a
        for i,(x,y) in enumerate(edges):
            if mask>>i & 1:
                a,b=f(x),f(y)
                if a!=b: par[a]=b
        labA=[None]*n
        mp={}
        for i in range(n):
            r=f(i)
            if r not in mp: mp[r]=len(mp)
            labA[i]=mp[r]
        if len(mp)!=n-bin(mask).count('1'): continue
        comp=F^mask
        par=list(range(n))
        def g(a):
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            return a
        for i,(x,y) in enumerate(edges):
            if comp>>i & 1:
                a,b=g(x),g(y)
                if a!=b: par[a]=b
        labB=[None]*n; mp2={}
        for i in range(n):
            r=g(i)
            if r not in mp2: mp2[r]=len(mp2)
            labB[i]=mp2[r]
        if len(mp2)!=n-bin(comp).count('1'): continue
        t=sgn((labA[0],labA[1],labA[2]),(labB[0],labB[1],labB[2]))
        if t==0: continue
        cA=len(mp); cB=len(mp2)
        if (cA,cB)==(3,1): u+=t
        elif (cA,cB)==(2,2): v+=t
    return u,v
n=6; m=8
allE=[(i,j) for i in range(n) for j in range(i+1,n)]
ok=0; tot=0; bad=[]; nz=0
for E in itertools.combinations(allE, m):
    u,v=Sboth(n,list(E)); tot+=1
    if u+v==0: ok+=1
    else: bad.append((E,(u,v)))
    if u!=0 or v!=0: nz+=1
print('n=6 m=8 exhaustive: graphs',tot,'shape',ok,'nonzero_S',nz)
for b in bad[:5]: print('BAD',b)
