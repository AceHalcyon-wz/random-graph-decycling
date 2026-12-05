"""R2082: Hall gate on 3-connected graphs (n=7 m=12; n=8 m=12)."""
import random, sys
from collections import defaultdict
sys.path.insert(0, '.')
from arm_2076 import forests, clsmask, OK, tmed, arm_edges

def valid(n,E,Fp,Gp,u,v,w):
    return (clsmask(n,E,Fp,u,v,w,True),clsmask(n,E,Gp,u,v,w,True)) in OK
def moves(n,E,F,G,u,v,w):
    out=set()
    for i in range(len(E)):
        if (G>>i)&1 and not (F>>i)&1:
            Fp,Gp=F|(1<<i),G&~(1<<i)
            if valid(n,E,Fp,Gp,u,v,w): out.add((Fp,Gp))
    m=tmed(n,E,G,u,v,w)
    for base in ([m] if m is not None else [])+[v]:
        for t in (u,w):
            A=arm_edges(n,E,G,base,t)
            if A:
                Fp,Gp=F|A,G&~A
                if valid(n,E,Fp,Gp,u,v,w): out.add((Fp,Gp))
    return list(out)
def is3conn(n,E):
    adj=[set() for _ in range(n)]
    for a,b in E: adj[a].add(b); adj[b].add(a)
    def conn(skip):
        st=[next(i for i in range(n) if i!=skip)]; seen=set(st)
        while st:
            x=st.pop()
            for y in adj[x]:
                if y!=skip and y not in seen: seen.add(y); st.append(y)
        return len(seen)==n-1
    if not all(conn(s) for s in range(n)): return False
    for a,b in E:
        seen={a}; st=[a]
        while st:
            x=st.pop()
            for y in adj[x]:
                yy=a if y==b else y
                if yy not in seen: seen.add(yy); st.append(yy)
        if len(seen)!=n-1: return False
    return True
def rand3(n,m,seed):
    rnd=random.Random(seed); al=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(2000):
        rnd.shuffle(al); E=al[:m]
        if is3conn(n,E):
            vs=list(range(n)); rnd.shuffle(vs); return E,vs[0],vs[1],vs[2]
    return None
def run(n,m,seed):
    r=rand3(n,m,seed)
    if not r: print(f'no 3conn sample n={n} m={m} s={seed}'); return
    E,u,v,w=r
    FS=forests(n,E); cls={mk:clsmask(n,E,mk,u,v,w) for mk in FS}
    by={}
    for mk in FS: by.setdefault(cls[mk],[]).append(mk)
    if not by.get('1') or not by.get('5'):
        print(f'n={n} m={m} degenerate'); return
    mono=lambda mk: tuple(i for i in range(len(E)) if (mk>>i)&1)
    neg=defaultdict(list)
    for F in by['1']:
        for G in by['5']: neg[tuple(sorted(mono(F)+mono(G)))].append((F,G))
    nomove=0; fail=0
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
    print(f'3conn n={n} m={m} s={seed}: bad={sum(len(b) for b in neg.values())} buckets={len(neg)} nomove={nomove} bucketFails={fail}')
if __name__=='__main__':
    run(7,12,1); run(8,12,2)
