
# -*- coding: utf-8 -*-
# r1578c_deg2.py : is there an exact degree-2 recursion for Delta (level-4 signed double-forest count)?
import random

TOP=(0,0,0); T1t=(0,0,1); T2t=(0,1,0); PA=(0,1,1); BOT=(0,1,2)
def lab_beta(n,edges,mask):
    par=list(range(n)); beta=0
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            ru,rv=find(u),find(v)
            if ru==rv: beta+=1; continue
            par[ru]=rv
    mp={}; nxt=0; lab=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        lab[v]=mp[r]
    return lab,beta
def tpart(lab):
    a,b,c=lab[0],lab[1],lab[2]
    if a==b==c: return TOP
    if a==b: return T1t
    if a==c: return T2t
    if b==c: return PA
    return BOT
SGN={(BOT,TOP):1,(PA,T1t):-1,(PA,T2t):-1,(T1t,T2t):-1}

def delta_counts(n,edges):
    """return (c31, c22, Sboth dict) over BOTH-FOREST colorings only"""
    m=len(edges); full=(1<<m)-1
    c31=c22=0; bytype={}
    for mask in range(1<<m):
        la,ba=lab_beta(n,edges,mask)
        if ba: continue
        lb,bb=lab_beta(n,edges,full-mask)
        if bb: continue
        s=SGN.get((tpart(la),tpart(lb)),0)
        if s==0: continue
        key=(len(set(la)),len(set(lb)))
        bytype[key]=bytype.get(key,0)+s
        if key==(3,1): c31+=s
        elif key==(2,2): c22+=s
        else: print('   UNEXPECTED both-forest signed key',key)
    return c31,c22,bytype

def delta(n,edges):
    a,b,_=delta_counts(n,edges); return a-b

rng=random.Random(20261023);

def add_deg2(n0,E0,z,x1,x2,rng):
    # remap old vertices 0..n0-1 to 0..n0-1 (skip z=n0), put z=n0, force edges z-x1,z-x2
    n=n0+1
    E=[tuple(sorted((z,x1))),tuple(sorted((z,x2)))]
    for (u,v) in E0:
        if len(E)>=n0+1:  # we want m = 2n-4 ; base has m0 edges, we add 2 -> need m0 = 2n-6 = 2n0-4
            pass
    return n,E

print('=== test: Delta(G) vs 2*Delta(G-z) for level-4 graphs with nonterminal deg-2 z ===')
tests=0; eq=0; out=[]
for trial in range(14):
    n0=rng.choice([4,5,6])
    # base graph on n0 vertices (terminals 0,1,2 among them), with m0 = 2*n0-4 edges
    m0=2*n0-4
    allE=[(i,j) for i in range(n0) for j in range(i+1,n0)]
    if m0>len(allE): continue
    E0=sorted(rng.sample(allE,m0))
    n=n0+1; z=n0
    x1,x2=rng.sample(range(n0),2)
    # z must be nonterminal: terminals 0,1,2 all < n0 ✓ (since n0>=4)
    E=sorted(set(E0+[tuple(sorted((z,x1))),tuple(sorted((z,x2)))]))
    m=len(E)
    if m!=2*n-4: 
        print('  skip m=%d need %d'%(m,2*n-4)); continue
    # check z degree exactly 2, z nonterminal
    dz=sum(1 for (u,v) in E if u==z or v==z)
    if dz!=2: print('  skip dz',dz); continue
    tests+=1
    dG=delta(n,E)
    # G-z : remove vertex z (relabel not needed, keep n-1 vertices 0..n0-1)
    Esub=[(u,v) for (u,v) in E if u!=z and v!=z]
    dsub=delta(n0,Esub)
    # G-z + edge x1x2 (a level-3 instance)
    Ex=Esub+[tuple(sorted((x1,x2)))]
    dx=delta(n0,sorted(set(Ex)))
    out.append((n,m,x1,x2,dG,dsub,dx))
    if dG==2*dsub: eq+=1
print('tests=%d  Delta(G)==2*Delta(G-z): %d'%(tests,eq))
for r in out[:14]:
    print('  n=%d m=%d x1=%d x2=%d  D(G)=%d  D(G-z)=%d (2x=%d)  D(G-z+x1x2)=%d'%r)

print()
print('=== also: is Delta(G-z+x1x2) always 0? (level 3 -> should be vacuous) ===')
print('nonzero count:', sum(1 for r in out if r[6]!=0), 'of', len(out))
