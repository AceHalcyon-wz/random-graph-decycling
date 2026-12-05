
# -*- coding: utf-8 -*-
# R1589: n=8 residual class = explicit small family; enumerate all and verify shape
import itertools, collections
NT=[3,4,5,6,7]; T=[0,1,2]; n=8; m=12
def enum_residual():
    out=[]
    intern=[(a,b) for a,b in itertools.combinations(NT,2)]
    for eTT in range(0,3):
        tedge=list(itertools.combinations(T,2))
        for tset in itertools.combinations(tedge,eTT):
            for eNT in range(0,5):
                eNN=m-eTT-eNT
                if eNN<0 or eNN>len(intern): continue
                ntedge=[(a,b) for a in NT for b in T]
                for ntset in itertools.combinations(ntedge,eNT):
                    ext=collections.Counter()
                    for (a,b) in ntset: ext[a]+=1
                    need={v:4-ext[v] for v in NT}
                    if any(x<0 or x>4 for x in need.values()): continue
                    needsum=sum(need.values())
                    if needsum!=2*eNN: continue
                    for iset in itertools.combinations(intern,eNN):
                        din=collections.Counter()
                        for (a,b) in iset: din[a]+=1; din[b]+=1
                        if all(din[v]==need[v] for v in NT):
                            out.append(tuple(sorted(list(iset)+list(ntset)+list(tset))))
    return sorted(set(out))
G=enum_residual()
print('n=8 residual graphs:',len(G))
print('sample',G[:2])
def sgn(tA,tB):
    if tA==(0,1,2) and tB==(0,0,0): return 1
    if (tA,tB) in (((0,1,1),(0,0,1)), ((0,1,1),(0,1,0)), ((0,0,1),(0,1,0))): return -1
    return 0
def Sboth(n,edges):
    mm=len(edges); u=v=0; F=(1<<mm)-1
    for mask in range(1<<mm):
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
ok=0; bad=[]; nz=0
for E in G:
    u,v=Sboth(n,list(E))
    if u+v==0: ok+=1
    else: bad.append((E,(u,v)))
    if u or v: nz+=1
print('shape',ok,'/',len(G),'nonzero',nz)
for b in bad[:5]: print('BAD',b)
