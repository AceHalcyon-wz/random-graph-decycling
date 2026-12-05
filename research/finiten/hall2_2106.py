"""R2106: improved move family (arm-minus-G transfers) + corrected target; Hall per bucket."""
import sys, itertools
from collections import defaultdict
sys.path.insert(0,'.')
from hall_correct_2106 import forests, cls, tmed, arm_edges, pathv, GOOD

def moves2(n,E,F,G,u,v,w):
    out=set()
    for i in range(len(E)):
        if ((F^G)>>i)&1:
            for (X,Y) in ((F|(1<<i),G&~(1<<i)),(F&~(1<<i),G|(1<<i))):
                c1,c2=cls(n,E,X,u,v,w),cls(n,E,Y,u,v,w)
                if (c1,c2) in GOOD: out.add((X,Y))
                if (c2,c1) in GOOD: out.add((Y,X))
    # arms of F's Steiner tree (all three), plus arms of G rooted at v (harmonic fallback)
    arms=set()
    m=tmed(n,E,F,u,v,w)
    for base in ((m,) if m is not None else ()) + (v,):
        for t in (u,v,w):
            A=arm_edges(n,E,F,base,t)
            if A: arms.add(A)
    mg=tmed(n,E,G,u,v,w)
    for base in ((mg,) if mg is not None else ()):
        for t in (u,v,w):
            A=arm_edges(n,E,G,base,t)
            if A: arms.add(A)
    for A in arms:
        parts={A, A&~F, A&~G}
        for S in parts:
            if S:
                Fp,Gp=F&~S,G|S
                if (cls(n,E,Fp,u,v,w),cls(n,E,Gp,u,v,w)) in GOOD: out.add((Fp,Gp))
                if (cls(n,E,Gp,u,v,w),cls(n,E,Fp,u,v,w)) in GOOD: out.add((Gp,Fp))
                Gp2,Fp2=G&~S,F|S
                if (cls(n,E,Fp2,u,v,w),cls(n,E,Gp2,u,v,w)) in GOOD: out.add((Fp2,Gp2))
                if (cls(n,E,Gp2,u,v,w),cls(n,E,Fp2,u,v,w)) in GOOD: out.add((Gp2,Fp2))
    return list(out)

def run(name,n,E,u,v,w):
    FS=forests(n,E)
    c={mk:cls(n,E,mk,u,v,w) for mk in FS}
    by={}
    for mk in FS: by.setdefault(c[mk],[]).append(mk)
    mono=lambda mk: tuple(i for i in range(len(E)) if (mk>>i)&1)
    neg=defaultdict(list)
    for F in by.get('1',[]):
        for G in by.get('5',[]): neg[tuple(sorted(mono(F)+mono(G)))].append((F,G))
    nomove=fail=0
    for k,bs in neg.items():
        mg={}
        def aug(bi,seen):
            for gp in moves2(n,E,bi[0],bi[1],u,v,w):
                if gp in seen: continue
                seen.add(gp)
                if gp not in mg or aug(mg[gp],seen): mg[gp]=bi; return True
            return False
        if not all(aug(bi,set()) for bi in bs): fail+=1
        for F,G in bs:
            if not moves2(n,E,F,G,u,v,w): nomove+=1
    return sum(len(b) for b in neg.values()), len(neg), nomove, fail

if __name__=='__main__':
    named = {
      'C5':(5,[(0,1),(1,2),(2,3),(3,4),(4,0)]),
      'C6':(6,[(i,(i+1)%6) for i in range(6)]),
      'C7':(7,[(i,(i+1)%7) for i in range(7)]),
      'K33':(6,[(a,3+b) for a in range(3) for b in range(3)]),
    }
    for name,(n,E) in named.items():
        Es={frozenset(x) for x in E}
        tr=[(u,v,w) for (u,v,w) in itertools.combinations(range(n),3) if frozenset((u,v)) not in Es and frozenset((v,w)) not in Es]
        T=B=NM=FL=0
        for (u,v,w) in tr:
            t,b,nm,fl=run(name,n,E,u,v,w); T+=t; B+=b; NM+=nm; FL+=fl
        print(f'{name}: domain triples={len(tr)} bad={T} buckets={B} nomove={NM} bucketFails={FL}',flush=True)
