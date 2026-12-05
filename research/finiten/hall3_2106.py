"""R2106/2108: move family with arm prefixes/suffixes; corrected target."""
import sys
from collections import defaultdict
sys.path.insert(0,'.')
from hall_correct_2106 import forests, cls, tmed, arm_edges, pathv, GOOD

def armlist(n,E,H,m,t):
    vs=pathv(n,E,H,m,t)
    if vs is None: return []
    out=[]
    for i in range(len(vs)-1):
        for j,(p,q) in enumerate(E):
            if (H>>j)&1 and {p,q}=={vs[i],vs[i+1]}: out.append(j); break
    return out

def moves3(n,E,F,G,u,v,w):
    out=set()
    def add(X,Y):
        c1,c2=cls(n,E,X,u,v,w),cls(n,E,Y,u,v,w)
        if (c1,c2) in GOOD: out.add((X,Y))
        if (c2,c1) in GOOD: out.add((Y,X))
    for i in range(len(E)):
        if ((F^G)>>i)&1:
            add(F|(1<<i), G&~(1<<i)); add(F&~(1<<i), G|(1<<i))
    m=tmed(n,E,F,u,v,w)
    S=set()
    if m is not None:
        for t in (u,v,w):
            seq=armlist(n,E,F,m,t)
            if not seq: continue
            for k in range(1,len(seq)+1):
                mask=0
                for j in seq[:k]: mask|=1<<j
                S.add(mask)
                mask2=0
                for j in seq[len(seq)-k:]: mask2|=1<<j
                S.add(mask2)
    for A in list(S):
        for Sx in (A, A&~F, A&~G):
            if Sx:
                add(F&~Sx, G|Sx); add(G&~Sx, F|Sx)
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
            for gp in moves3(n,E,bi[0],bi[1],u,v,w):
                if gp in seen: continue
                seen.add(gp)
                if gp not in mg or aug(mg[gp],seen): mg[gp]=bi; return True
            return False
        if not all(aug(bi,set()) for bi in bs): fail+=1
        for F,G in bs:
            if not moves3(n,E,F,G,u,v,w): nomove+=1
    return sum(len(b) for b in neg.values()), len(neg), nomove, fail

if __name__=='__main__':
    import itertools, time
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
        print(f'{name}: triples={len(tr)} bad={T} buckets={B} nomove={NM} bucketFails={FL}',flush=True)
