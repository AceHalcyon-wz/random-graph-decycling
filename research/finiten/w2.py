"""R2084: does width-2 set transfer repair the width-1 defects? (3-connected graphs)"""
import random, itertools, sys
sys.path.insert(0, '.')
from arm_2076 import forests, clsmask, OK, tmed, arm_edges
from hall3c import is3conn

def valid(n,E,Fp,Gp,u,v,w):
    return (clsmask(n,E,Fp,u,v,w,True),clsmask(n,E,Gp,u,v,w,True)) in OK
def moves(n,E,F,G,u,v,w,wmax=1):
    out=set()
    gf=G&~F; idx=[i for i in range(len(E)) if (gf>>i)&1]
    for k in range(1,wmax+1):
        for S in itertools.combinations(idx,k):
            A=0
            for i in S: A|=1<<i
            Fp,Gp=F|A,G&~A
            if valid(n,E,Fp,Gp,u,v,w): out.add((Fp,Gp))
    m=tmed(n,E,G,u,v,w)
    for base in ([m] if m is not None else [])+[v]:
        for t in (u,w):
            A=arm_edges(n,E,G,base,t)
            if A:
                Fp,Gp=F|A,G&~A
                if valid(n,E,Fp,Gp,u,v,w): out.add((Fp,Gp))
    return list(out)
def rand3(n,m,seed):
    rnd=random.Random(seed); al=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(2000):
        rnd.shuffle(al); E=al[:m]
        if is3conn(n,E):
            vs=list(range(n)); rnd.shuffle(vs); return E,vs[0],vs[1],vs[2]
def run(n,m,seed):
    r=rand3(n,m,seed)
    if not r: print('no sample',n,m,seed); return
    E,u,v,w=r
    FS=forests(n,E); cls={mk:clsmask(n,E,mk,u,v,w) for mk in FS}
    by={}
    for mk in FS: by.setdefault(cls[mk],[]).append(mk)
    if not by.get('1') or not by.get('5'): print('degenerate',seed); return
    mono=lambda mk: tuple(i for i in range(len(E)) if (mk>>i)&1)
    neg={}
    for F in by['1']:
        for G in by['5']: neg.setdefault(tuple(sorted(mono(F)+mono(G))),[]).append((F,G))
    fails=[]
    for k,bs in neg.items():
        mg={}
        def aug(bi,seen):
            for gp in moves(n,E,bi[0],bi[1],u,v,w,1):
                if gp in seen: continue
                seen.add(gp)
                if gp not in mg or aug(mg[gp],seen): mg[gp]=bi; return True
            return False
        if not all(aug(bi,set()) for bi in bs): fails.append(k)
    fixed=0
    for k in fails:
        bs=neg[k]; mg={}
        def aug2(bi,seen):
            for gp in moves(n,E,bi[0],bi[1],u,v,w,2):
                if gp in seen: continue
                seen.add(gp)
                if gp not in mg or aug2(mg[gp],seen): mg[gp]=bi; return True
            return False
        if all(aug2(bi,set()) for bi in bs): fixed+=1
    nomove1=sum(1 for k,bs in neg.items() for F,G in bs if not moves(n,E,F,G,u,v,w,1))
    nomove2=sum(1 for k,bs in neg.items() for F,G in bs if not moves(n,E,F,G,u,v,w,2)) if fails else -1
    print(f'3conn n={n} m={m} s={seed}: bad={sum(len(b) for b in neg.values())} buckets={len(neg)} '
          f'w1_fails={len(fails)} w2_fixed={fixed} nomove_w1={nomove1} nomove_w2={nomove2}')
if __name__=='__main__':
    run(7,12,1); run(7,12,2); run(7,12,3)
