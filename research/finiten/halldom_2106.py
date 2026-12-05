"""R2106: Hall test on MTP-DOMAIN triples only (uv, vw not in E), corrected target."""
import sys, itertools
from collections import defaultdict
sys.path.insert(0,'.')
from hall_correct_2106 import forests, cls, moves, GOOD, BAD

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
            for gp in moves(n,E,bi[0],bi[1],u,v,w):
                if gp in seen: continue
                seen.add(gp)
                if gp not in mg or aug(mg[gp],seen): mg[gp]=bi; return True
            return False
        if not all(aug(bi,set()) for bi in bs): fail+=1
        for F,G in bs:
            if not moves(n,E,F,G,u,v,w): nomove+=1
    return sum(len(b) for b in neg.values()), len(neg), nomove, fail

if __name__=='__main__':
    named = {
      'C5':(5,[(0,1),(1,2),(2,3),(3,4),(4,0)]),
      'C6':(6,[(i,(i+1)%6) for i in range(6)]),
      'C7':(7,[(i,(i+1)%7) for i in range(7)]),
      'K33':(6,[(a,3+b) for a in range(3) for b in range(3)]),
      'K44':(8,[(a,4+b) for a in range(4) for b in range(4)]),
      'Petersen':(10,[(i,(i+1)%5) for i in range(5)]+[(i,i+5) for i in range(5)]+[(i+5,((i+2)%5)+5) for i in range(5)]),
      'Q3':(8,[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]),
      'Heawood':(14,[(i,(i+1)%7) for i in range(7)]+[(i,7+(i+1)%7) for i in range(7)]+[(i,7+i) for i in range(7)]+[(i,7+(i+2)%7) for i in range(7)]),
    }
    for name,(n,E) in named.items():
        Es={frozenset(x) for x in E}
        triples=[(u,v,w) for (u,v,w) in itertools.combinations(range(n),3)
                 if frozenset((u,v)) not in Es and frozenset((v,w)) not in Es]
        T=bb=bn=bnm=bf=0
        shown=0
        for (u,v,w) in triples:
            bad,buckets,nomove,fail=run(name,n,E,u,v,w)
            T+=1; bb+=bad; bn+=buckets; bnm+=nomove; bf+=fail
            if fail and shown<3:
                print(f'   FAIL {name} ({u},{v},{w}): bad={bad} buckets={buckets} nomove={nomove} bucketFails={fail}')
                shown+=1
        print(f'{name}: domain triples={T} bad={bb} buckets={bn} nomove={bnm} bucketFails={bf}')
