
# -*- coding: utf-8 -*-
# R1588: residual class structure; n=7 residual is fully classified (K4 + perfect matching to terminals deg (2,1,1))
import itertools
# 1) re-derive counting bound (paper-level): non-term deg>=4, m=2n-4
for n in range(5,12):
    m=2*n-4; tot=2*m
    needs=4*(n-3)
    internal_max=2*((n-3)*(n-4)//2)
    ext_needed=max(0,needs-internal_max)
    print('n',n,'nonTermSum>=',needs,'total',tot,'termSumMax',tot-needs,'internal_max',internal_max,'ext_needed',ext_needed)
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
        mp={}; labA=[0]*n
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
        mp2={}; labB=[0]*n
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
# 2) n=7 residual: nonterm {3,4,5,6} K4 + matching to terminals with degrees (2,1,1)
n=7
K4=[(3,4),(3,5),(3,6),(4,5),(4,6),(5,6)]
slots=[0,0,1,2]  # terminal multiset for degrees (2,1,1)
perns=set(itertools.permutations(slots))
graphs=[]
for perm in perns:
    E=K4+[(3+j,perm[j]) for j in range(4)]
    graphs.append(tuple(sorted(E)))
graphs=sorted(set(graphs))
print('n=7 residual candidates',len(graphs))
ok=0; bad=[]; nz=0
for E in graphs:
    u,v=Sboth(n,list(E))
    if u+v==0: ok+=1
    else: bad.append((E,(u,v)))
    if u or v: nz+=1
print('shape',ok,'/',len(graphs),'nonzero',nz)
for b in bad[:4]: print('BAD',b)
