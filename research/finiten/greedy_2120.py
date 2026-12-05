"""R2120: greedy canonical matching per bucket for the simplified separation target."""
import sys, itertools
from collections import defaultdict
sys.path.insert(0,'.')
from hall_correct_2106 import forests, cls
from pathmove_2118 import path_edges, GOOD
from canonrule_2119 import single_moves

def cands(n,E,F,G,u,v,w):
    out=[]
    P=path_edges(n,E,G,v,w)
    if P is not None and not (P&F):
        Fp,Gp=F|P,G&~P
        if (cls(n,E,Fp,u,v,w),cls(n,E,Gp,u,v,w)) in GOOD: out.append((Fp,Gp))
    out.extend(single_moves(n,E,F,G,u,v,w))
    return [x for x in dict.fromkeys(out)]

def run(name,n,E,u,v,w):
    FS=forests(n,E); c={mk:cls(n,E,mk,u,v,w) for mk in FS}
    by={}
    for mk in FS: by.setdefault(c[mk],[]).append(mk)
    mono=lambda mk: tuple(i for i in range(len(E)) if (mk>>i)&1)
    neg=defaultdict(list)
    for F in by.get('5',[]):
        for G in by.get('1',[])+by.get('vw',[]):
            neg[tuple(sorted(mono(F)+mono(G)))].append((F,G))
    fail=0; nomove=0
    for k,bs in neg.items():
        used=set(); ok=True
        for (F,G) in sorted(bs):
            cand=cands(n,E,F,G,u,v,w)
            if not cand: nomove+=1; ok=False; continue
            pick=None
            for im in cand:
                if im not in used: pick=im; break
            if pick is None: ok=False
            else: used.add(pick)
        if not ok: fail+=1
    return sum(len(b) for b in neg.values()), len(neg), nomove, fail

named={'C5':(5,[(0,1),(1,2),(2,3),(3,4),(4,0)]),
       'C6':(6,[(i,(i+1)%6) for i in range(6)]),
       'C7':(7,[(i,(i+1)%7) for i in range(7)]),
       'K33':(6,[(a,3+b) for a in range(3) for b in range(3)])}
for name,(n,E) in named.items():
    Es={frozenset(x) for x in E}
    tr=[(u,v,w) for (u,v,w) in itertools.combinations(range(n),3) if frozenset((u,v)) not in Es and frozenset((v,w)) not in Es]
    T=B=NM=FL=0
    for (u,v,w) in tr:
        t,b,nm,fl=run(name,n,E,u,v,w); T+=t; B+=b; NM+=nm; FL+=fl
    print(f'{name}: bad={T} buckets={B} nomove={NM} greedyFailBuckets={FL}',flush=True)
