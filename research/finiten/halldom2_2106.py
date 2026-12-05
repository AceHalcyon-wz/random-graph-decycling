import sys, itertools, time
from collections import defaultdict
sys.path.insert(0,'.')
from hall_correct_2106 import forests, cls
from hall2_2106 import moves2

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
    named={
      'Q3':(8,[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]),
      'Petersen':(10,[(i,(i+1)%5) for i in range(5)]+[(i,i+5) for i in range(5)]+[(i+5,((i+2)%5)+5) for i in range(5)]),
      'K44':(8,[(a,4+b) for a in range(4) for b in range(4)]),
    }
    for name,(n,E) in named.items():
        Es={frozenset(x) for x in E}
        tr=[(u,v,w) for (u,v,w) in itertools.combinations(range(n),3) if frozenset((u,v)) not in Es and frozenset((v,w)) not in Es]
        for (u,v,w) in tr[:4]:
            t0=time.time(); bad,buckets,nm,fl=run(name,n,E,u,v,w)
            print(f'{name} ({u},{v},{w}): bad={bad} buckets={buckets} nomove={nm} bucketFails={fl} [{time.time()-t0:.0f}s]',flush=True)
