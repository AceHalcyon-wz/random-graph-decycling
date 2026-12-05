"""R2118: canonical path-transfer for the simplified separation target.
bad (F in class 5, G in {1,vw}); P = unique v-w path of G; move P: (F|P, G&~P).
Check validity (class image) and per-bucket injectivity."""
import sys, itertools
from collections import defaultdict
sys.path.insert(0,'.')
from hall_correct_2106 import forests, cls, pathv

GOOD = {('vw','uv'),('vw','uw'),('vw','5'),('uw','uv'),('uw','uw'),('uw','5')}
BADPAIR = {('5','1'),('5','vw')}

def path_edges(n,E,G,v,w):
    vs=pathv(n,E,G,v,w)
    if vs is None: return None
    A=0
    for i in range(len(vs)-1):
        for j,(p,q) in enumerate(E):
            if (G>>j)&1 and {p,q}=={vs[i],vs[i+1]}: A|=1<<j; break
    return A

def canon(n,E,F,G,u,v,w):
    P=path_edges(n,E,G,v,w)
    if P is None: return None
    if P & F: return ('OCCLUDED',None)
    Fp, Gp = F|P, G&~P
    c1,c2=cls(n,E,Fp,u,v,w),cls(n,E,Gp,u,v,w)
    if (c1,c2) in GOOD: return ('OK',(Fp,Gp))
    return ('BADIMAGE',(c1,c2))

def run(name,n,E,u,v,w):
    FS=forests(n,E); c={mk:cls(n,E,mk,u,v,w) for mk in FS}
    by={}
    for mk in FS: by.setdefault(c[mk],[]).append(mk)
    mono=lambda mk: tuple(i for i in range(len(E)) if (mk>>i)&1)
    neg=defaultdict(list)
    for F in by.get('5',[]):
        for G in by.get('1',[])+by.get('vw',[]):
            neg[tuple(sorted(mono(F)+mono(G)))].append((F,G))
    tot=ok=occ=badimg=0; coll=0; fails=0
    for k,bs in neg.items():
        seen={}
        bucket_fail=False
        for (F,G) in bs:
            tot+=1
            r=canon(n,E,F,G,u,v,w)
            if r is None: badimg+=1; bucket_fail=True; continue
            if r[0]=='OCCLUDED': occ+=1; bucket_fail=True; continue
            if r[0]=='BADIMAGE': badimg+=1; bucket_fail=True; continue
            ok+=1
            im=r[1]
            if im in seen: coll+=1
            seen[im]=1
        if bucket_fail or any(v>1 for v in [1]): pass
        if bucket_fail: fails+=1
    return tot,ok,occ,badimg,coll,fails,len(neg)

named={'C5':(5,[(0,1),(1,2),(2,3),(3,4),(4,0)]),
       'C6':(6,[(i,(i+1)%6) for i in range(6)]),
       'C7':(7,[(i,(i+1)%7) for i in range(7)]),
       'K33':(6,[(a,3+b) for a in range(3) for b in range(3)])}
for name,(n,E) in named.items():
    Es={frozenset(x) for x in E}
    tr=[(u,v,w) for (u,v,w) in itertools.combinations(range(n),3) if frozenset((u,v)) not in Es and frozenset((v,w)) not in Es]
    T=OK=OC=BI=CO=FA=BU=0
    for (u,v,w) in tr:
        t,ok,oc,bi,co,fa,bu=run(name,n,E,u,v,w)
        T+=t; OK+=ok; OC+=oc; BI+=bi; CO+=co; FA+=fa; BU+=bu
    print(f'{name}: badpairs={T} canonical_ok={OK} occluded={OC} badimage={BI} collisions={CO} failingBuckets={FA}/{BU}',flush=True)
