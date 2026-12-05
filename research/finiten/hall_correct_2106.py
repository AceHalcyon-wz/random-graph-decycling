"""R2106: Hall test with CORRECT class labels and corrected target set.

Classes (true convention): '1' = u,v,w all connected; 'uv','uw','vw' = exactly
that pair connected; '5' = all separate.
Target for T_bug = ab + ac + bc + c(Z-n) - n e:
  GOOD = {(uv,vw),(uv,uw),(vw,uw),(uw,uv),(uw,vw),(uw,uw),(uw,5)}
  BAD  = (1,5)
Moves: single-edge transfer (both directions) + arm transfers (u/w arms of the
Steiner tree of F or G, both bases) + transpose.  Hall per edge-multiset bucket.
"""
import sys, itertools
from collections import defaultdict
sys.path.insert(0, '.')

GOOD = {('uv','vw'),('uv','uw'),('vw','uw'),('uw','uv'),('uw','vw'),('uw','uw'),('uw','5')}
BAD  = ('1','5')

def forests(n, E):
    m=len(E); out=[]
    for mk in range(1<<m):
        par=list(range(n))
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        ok=True
        for i,(a,b) in enumerate(E):
            if (mk>>i)&1:
                ra,rb=find(a),find(b)
                if ra==rb: ok=False; break
                par[ra]=rb
        if ok: out.append(mk)
    return out

def cls(n,E,mk,u,v,w):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(a,b) in enumerate(E):
        if (mk>>i)&1:
            ra,rb=find(a),find(b)
            if ra!=rb: par[ra]=rb
    su,sv,sw=find(u),find(v),find(w)
    if su==sv==sw: return '1'
    if su==sv: return 'uv'
    if su==sw: return 'uw'
    if sv==sw: return 'vw'
    return '5'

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
    while cur is not None: vs.append(cur); cur=prev[cur][0] if prev[cur] else None
    return vs

def tmed(n,E,G,u,v,w):
    a=pathv(n,E,G,u,v); b=pathv(n,E,G,v,w); c=pathv(n,E,G,u,w)
    if not a or not b or not c: return None
    s=set(a)&set(b)&set(c)
    return list(s)[0] if s else None

def arm_edges(n,E,G,m,t):
    vs=pathv(n,E,G,m,t)
    if vs is None: return 0
    A=0
    for i in range(len(vs)-1):
        for j,(p,q) in enumerate(E):
            if (G>>j)&1 and {p,q}=={vs[i],vs[i+1]}: A|=1<<j; break
    return A

def moves(n,E,F,G,u,v,w):
    out=set(); gf=G&~F
    for i in range(len(E)):
        if (gf>>i)&1:
            Fp,Gp=F|(1<<i),G&~(1<<i)
            c1,c2=cls(n,E,Fp,u,v,w),cls(n,E,Gp,u,v,w)
            if (c1,c2) in GOOD: out.add((Fp,Gp))
            if (c2,c1) in GOOD: out.add((Gp,Fp))
    arms=set()
    for base in (tmed(n,E,F,u,v,w),tmed(n,E,G,u,v,w),v):
        if base is None: continue
        for t in (u,w):
            for H in (F,G):
                A=arm_edges(n,E,H,base,t)
                if A: arms.add(A)
    for A in arms:
        for (X,Y) in ((F,G),(G,F)):
            if A & X: continue
            Xp,Yp=X|A,Y&~A
            c1,c2=cls(n,E,Xp,u,v,w),cls(n,E,Yp,u,v,w)
            if (c1,c2) in GOOD: out.add((Xp,Yp))
            if (c2,c1) in GOOD: out.add((Yp,Xp))
    return list(out)

def run(name,n,E,u,v,w,verbose=False):
    FS=forests(n,E)
    c={mk:cls(n,E,mk,u,v,w) for mk in FS}
    by={}
    for mk in FS: by.setdefault(c[mk],[]).append(mk)
    mono=lambda mk: tuple(i for i in range(len(E)) if (mk>>i)&1)
    neg=defaultdict(list)
    for F in by.get('1',[]):
        for G in by.get('5',[]): neg[tuple(sorted(mono(F)+mono(G)))].append((F,G))
    nomove=fail=0; tight=0; tightbij=0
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
    print(f'{name} ({u},{v},{w}): bad={sum(len(b) for b in neg.values())} buckets={len(neg)} nomove={nomove} bucketFails={fail}')

if __name__=='__main__':
    Q3=[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
    K33=[(a,3+b) for a in range(3) for b in range(3)]
    W4=[(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)]
    K4=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    C5=[(0,1),(1,2),(2,3),(3,4),(4,0)]
    C7=[(i,(i+1)%7) for i in range(7)]
    prism=[(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)]
    run('C5',5,C5,0,1,2)
    run('C7',7,C7,0,1,2)
    run('K4',4,K4,0,1,2)
    run('W4',5,W4,0,1,2)
    run('K33',6,K33,0,3,1)
    run('prism3',6,prism,0,1,2)
    run('Q3',8,Q3,0,1,6)
    run('Q3b',8,Q3,0,2,5)
