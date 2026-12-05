"""R2119: canonical injection rule = path-transfer (if valid) else smallest-index single-edge move.
Test per-bucket injectivity on the simplified separation target."""
import sys, itertools
from collections import defaultdict
sys.path.insert(0,'.')
from hall_correct_2106 import forests, cls
from pathmove_2118 import path_edges, GOOD

def single_moves(n,E,F,G,u,v,w):
    out=[]
    for i in range(len(E)):
        if ((F^G)>>i)&1:
            for (X,Y) in ((F|(1<<i),G&~(1<<i)),(F&~(1<<i),G|(1<<i))):
                c1,c2=cls(n,E,X,u,v,w),cls(n,E,Y,u,v,w)
                if (c1,c2) in GOOD: out.append((X,Y))
                if (c2,c1) in GOOD: out.append((Y,X))
    return out

def rule(n,E,F,G,u,v,w):
    P=path_edges(n,E,G,v,w)
    if P is not None and not (P&F):
        Fp,Gp=F|P,G&~P
        if (cls(n,E,Fp,u,v,w),cls(n,E,Gp,u,v,w)) in GOOD: return (Fp,Gp)
    mv=single_moves(n,E,F,G,u,v,w)
    return mv[0] if mv else None

def run(name,n,E,u,v,w):
    FS=forests(n,E); c={mk:cls(n,E,mk,u,v,w) for mk in FS}
    by={}
    for mk in FS: by.setdefault(c[mk],[]).append(mk)
    mono=lambda mk: tuple(i for i in range(len(E)) if (mk>>i)&1)
    neg=defaultdict(list)
    for F in by.get('5',[]):
        for G in by.get('1',[])+by.get('vw',[]):
            neg[tuple(sorted(mono(F)+mono(G)))].append((F,G))
    nomove=0; coll=0; fail=0
    for k,bs in neg.items():
        seen={}
        bad=False
        for (F,G) in bs:
            im=rule(n,E,F,G,u,v,w)
            if im is None: nomove+=1; bad=True; continue
            if im in seen: coll+=1; bad=True
            seen[im]=1
        if bad: fail+=1
    return sum(len(b) for b in neg.values()), len(neg), nomove, coll, fail

named={'C5':(5,[(0,1),(1,2),(2,3),(3,4),(4,0)]),
       'C6':(6,[(i,(i+1)%6) for i in range(6)]),
       'C7':(7,[(i,(i+1)%7) for i in range(7)]),
       'K33':(6,[(a,3+b) for a in range(3) for b in range(3)])}
for name,(n,E) in named.items():
    Es={frozenset(x) for x in E}
    tr=[(u,v,w) for (u,v,w) in itertools.combinations(range(n),3) if frozenset((u,v)) not in Es and frozenset((v,w)) not in Es]
    T=B=NM=CO=FL=0
    for (u,v,w) in tr:
        t,b,nm,co,fl=run(name,n,E,u,v,w); T+=t; B+=b; NM+=nm; CO+=co; FL+=fl
    print(f'{name}: bad={T} buckets={B} nomove={NM} collisions={CO} failingBuckets={FL}',flush=True)
