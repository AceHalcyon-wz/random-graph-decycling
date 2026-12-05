
import random
from collections import defaultdict
from rep_2071 import forests, clsmask, OK
def pathv(n,E,G,a,b):
    adj=defaultdict(list)
    for i,(x,y) in enumerate(E):
        if (G>>i)&1: adj[x].append((y,i)); adj[y].append((x,i))
    prev={a:None}; dq=[a]
    while dq:
        x=dq.pop(0)
        if x==b: break
        for y,i in adj[x]:
            if y not in prev: prev[y]=(x,i); dq.append(y)
    if b not in prev: return None
    vs=[]; cur=b
    while cur is not None:
        vs.append(cur); cur=prev[cur][0] if prev[cur] else None
    vs.reverse(); return vs
def tm(n,E,G,u,v,w):
    a=pathv(n,E,G,u,v); b=pathv(n,E,G,v,w); c=pathv(n,E,G,u,w)
    if not a or not b or not c: return None
    s=set(a)&set(b)&set(c); return list(s)[0] if s else None
def ae(n,E,G,m,t):
    vs=pathv(n,E,G,m,t)
    if vs is None: return None
    A=0
    for i in range(len(vs)-1):
        for j,(p,q) in enumerate(E):
            if (G>>j)&1 and {p,q}=={vs[i],vs[i+1]}: A|=1<<j; break
    return A
def valid(n,E,Fp,Gp,u,v,w): return (clsmask(n,E,Fp,u,v,w,True),clsmask(n,E,Gp,u,v,w,True)) in OK
def moves_all(n,E,F,G,u,v,w):
    out=set(); gf,fg=G&~F,F&~G
    for i in range(len(E)):
        if not (gf>>i)&1: continue
        Fp,Gp=F|(1<<i),G&~(1<<i)
        if valid(n,E,Fp,Gp,u,v,w): out.add((Fp,Gp))
        for j in range(len(E)):
            if not (fg>>j)&1: continue
            Fq,Gq=Fp&~(1<<j),Gp|(1<<j)
            if valid(n,E,Fq,Gq,u,v,w): out.add((Fq,Gq))
    m=tm(n,E,G,u,v,w)
    for base in ([m] if m is not None else [])+[v]:
        for t in (u,w):
            A=ae(n,E,G,base,t)
            if A:
                Fp,Gp=F|A,G&~A
                if valid(n,E,Fp,Gp,u,v,w): out.add((Fp,Gp))
    return list(out)
def analyse(name,n,E,u,v,w):
    FS=forests(n,E); cls={mk:clsmask(n,E,mk,u,v,w) for mk in FS}
    by=defaultdict(list)
    for mk in FS: by[cls[mk]].append(mk)
    bad_by=defaultdict(list)
    for F in by['1']:
        for G in by['5']:
            key=tuple(sorted([i for i in range(len(E)) if (F>>i)&1]+[i for i in range(len(E)) if (G>>i)&1]))
            bad_by[key].append((F,G))
    nomove=0; fail=0; tot=0
    for key,bs in bad_by.items():
        mg={}
        def aug(bi,seen):
            for gp in moves_all(n,E,bi[0],bi[1],u,v,w):
                if gp in seen: continue
                seen.add(gp)
                if gp not in mg or aug(mg[gp],seen): mg[gp]=bi; return True
            return False
        if not all(aug(bi,set()) for bi in bs): fail+=1
        for F,G in bs:
            tot+=1
            if not moves_all(n,E,F,G,u,v,w): nomove+=1
    print(f"{name}: bad={tot} nomove={nomove} bucketFail={fail}/{len(bad_by)}")
K4=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
W4=[(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)]
K33=[(a,3+b) for a in range(3) for b in range(3)]
analyse('K4',4,K4,0,2,3); analyse('W4',5,W4,0,1,2); analyse('K33',6,K33,0,1,3)
