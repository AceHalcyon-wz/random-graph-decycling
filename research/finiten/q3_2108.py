import sys
from collections import defaultdict
sys.path.insert(0,'.')
from hall_correct_2106 import forests, cls
from hall3_2106 import moves3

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
    print(f'{name} ({u},{v},{w}): bad={sum(len(b) for b in neg.values())} buckets={len(neg)} nomove={nomove} bucketFails={fail}',flush=True)

Q3=[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
run('Q3',8,Q3,0,2,4)
run('Q3b',8,Q3,0,3,6)
K44=[(a,4+b) for a in range(4) for b in range(4)]
run('K44',8,K44,0,1,2)
