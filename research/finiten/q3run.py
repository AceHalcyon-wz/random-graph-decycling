"""R2090: Hall test on the cube Q3 (n=8, m=12), width-1 and width-2 repair."""
import itertools, sys
sys.path.insert(0, '.')
from arm_2076 import forests, clsmask, OK, tmed, arm_edges

Q3 = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]

def valid(n,E,Fp,Gp,u,v,w):
    return (clsmask(n,E,Fp,u,v,w,True),clsmask(n,E,Gp,u,v,w,True)) in OK
def moves(n,E,F,G,u,v,w,wmax):
    out=set(); gf=G&~F; idx=[i for i in range(len(E)) if (gf>>i)&1]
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

def run(n,E,u,v,w):
    FS=forests(n,E); cls={mk:clsmask(n,E,mk,u,v,w) for mk in FS}
    by={}
    for mk in FS: by.setdefault(cls[mk],[]).append(mk)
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
    print(f'Q3: bad={sum(len(b) for b in neg.values())} buckets={len(neg)} w1_fails={len(fails)} w2_fixed={fixed} nomove_w1={nomove1}')
if __name__=='__main__':
    for (u,v,w) in [(0,1,6),(0,2,5)]:
        print('triple',u,v,w); run(8,Q3,u,v,w)
