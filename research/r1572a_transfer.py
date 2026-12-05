# -*- coding: utf-8 -*-
import random, itertools
from collections import Counter, defaultdict

class DSU:
    def __init__(s,n): s.p=list(range(n))
    def f(s,x):
        while s.p[x]!=x: s.p[x]=s.p[s.p[x]]; x=s.p[x]
        return x
    def u(s,a,b):
        a=s.f(a); b=s.f(b)
        if a!=b: s.p[a]=b; return True
        return False
    def same(s,a,b): return s.f(a)==s.f(b)

def comps_of(n,edges,sel):
    d=DSU(n)
    for k,(x,y) in enumerate(edges):
        if sel>>k&1: d.u(x,y)
    roots={}
    for v in range(n):
        r=d.f(v)
        if r not in roots: roots[r]=len(roots)
    return d,[roots[d.f(v)] for v in range(n)],len(roots)

def is_forest(n,edges,sel):
    d=DSU(n)
    for k,(x,y) in enumerate(edges):
        if sel>>k&1:
            if not d.u(x,y): return False
    return True

def canon(vec):
    ids={}; out=[]
    for x in vec:
        if x not in ids: ids[x]=len(ids)
        out.append(ids[x])
    return tuple(out)

def term_part(n,edges,sel,terms,d,lab):
    out=[lab[t] for t in terms]
    return canon(out)

def analyze(n,edges,terms,verbose=True):
    m=len(edges); k=len(terms); full=(1<<m)-1
    rows=[]
    for mask in range(1<<m):
        if not is_forest(n,edges,mask): continue
        comp=full-mask
        if not is_forest(n,edges,comp): continue
        dA,labA,cA=comps_of(n,edges,mask)
        dB,labB,cB=comps_of(n,edges,comp)
        pA=term_part(n,edges,mask,terms,dA,labA)
        pB=term_part(n,edges,comp,terms,dB,labB)
        rows.append((mask,comp,cA,cB,pA,pB,labA,labB))
    # classify
    results={}
    # k=3 style: (1,3): cA==1, cB==3, pA=(0,0,..), pB=(0,1,2..)
    for (mask,comp,cA,cB,pA,pB,labA,labB) in rows:
        key=(cA,cB)
    # transfer: from (cA=1,cB=3, bB=3 all comps have terminal) move A-edge crossing B comps
    tgt=[]; src=[]
    for (mask,comp,cA,cB,pA,pB,labA,labB) in rows:
        if cA==1 and cB==k and len(set(pB))==k:  # generic (1,k) tight
            cands=[]
            for e,(x,y) in enumerate(edges):
                if mask>>e&1 and labB[x]!=labB[y]:
                    cands.append(e)
            src.append(((mask,comp,pA,pB),cands))
        if cA==2 and cB==2:
            cands=[]
            for e,(x,y) in enumerate(edges):
                if comp>>e&1 and labA[x]!=labA[y]:
                    cands.append(e)
            tgt.append(((mask,comp,pA,pB),cands))
    return rows,src,tgt

def rand_graph(rng,n,m):
    edges=set()
    for v in range(1,n):
        u=rng.randrange(v); edges.add((min(u,v),max(u,v)))
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allp)
    for e in allp:
        if len(edges)>=m: break
        edges.add(e)
    return sorted(edges)

rng=random.Random(20261029)
for k in (3,4):
    n = 6 if k==3 else 7
    m = 2*n-4
    print('==== k=%d n=%d m=%d'%(k,n,m))
    for t in range(3):
        E=rand_graph(rng,n,m); terms=tuple(range(k))
        rows,src,tgt=analyze(n,E,terms)
        # counts of relevant layers
        c1=Counter()
        for (mask,comp,cA,cB,pA,pB,labA,labB) in rows:
            c1[(cA,cB)]+=1
        print(' trial',t,'E=',E[:6],'... layer counts',dict(sorted(c1.items())))
        print('   #(1,%d) tight'%k, len(src), '  #(2,2)',len(tgt))
        # out-degree dist among (1,k) tight
        print('   out-deg dist (crossing A-edges):', sorted(Counter(len(c) for _,c in src).items()))
        print('   in-deg dist (crossing B-edges):', sorted(Counter(len(c) for _,c in tgt).items()))
        # check: for (1,3): out = #A-edges crossing => A is tree; number of crossing edges = 2 for k=3, and for k=4 = 3
