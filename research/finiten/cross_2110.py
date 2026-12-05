"""R2110: deletion-contraction of the corrected target.
T_c(H) = R^{uv}R^{vw} + Z R^{uw} - 2 Z D  (R^{xy} = sum over forests with x~y; D = sum with u,v,w connected).
Identity: T_c(H) = T_c(H-e) + t*CROSS_e + t^2*T_c(H/e).
Test CROSS_e >= 0 coefficient-wise (=> T_c >= 0 by induction on |E|)."""
import random
from collections import defaultdict
from math import comb
from poly3_2106 import polys

def Zpoly(n,E):
    if n<=0: return {0:1}
    f,_=polys(n,E); return {d:c for d,c in f[(1<<n)-1].items() if c}
def Rp(n,E,S):
    """S: set of terminals; sum over forests where all of S lie in one component."""
    if n<=0: return {0:1}
    f,tree=polys(n,E)
    V=(1<<n)-1; req=0
    for x in S: req|=1<<x
    acc=defaultdict(int)
    s=V
    while True:
        if (s&req)==req:
            tf=tree.get(s,0)
            if tf:
                k=bin(s).count('1')-1
                for d,c in f[V&~s].items(): acc[d+k]+=tf*c
        if s==0: break
        s=(s-1)&V
    return {d:c for d,c in acc.items() if c}
def add(*Ps):
    R=defaultdict(int)
    for P in Ps:
        for d,c in P.items(): R[d]+=c
    return {d:c for d,c in R.items() if c}
def mul(P,Q):
    R=defaultdict(int)
    for d1,c1 in P.items():
        for d2,c2 in Q.items(): R[d1+d2]+=c1*c2
    return {d:c for d,c in R.items() if c}
def sub(P,Q): return add(P,{d:-c for d,c in Q.items()})
def Tc(n,E,u,v,w):
    Z=Zpoly(n,E)
    Ruv=Rp(n,E,{u,v}); Rvw=Rp(n,E,{v,w}); Ruw=Rp(n,E,{u,w}); D=Rp(n,E,{u,v,w})
    return add(mul(Ruv,Rvw), mul(Z,Ruw), {d:-2*c for d,c in mul(Z,D).items()})
def contract(E,n,x,y):
    m={}; nxt=0
    for i in range(n):
        if i!=y: m[i]=nxt; nxt+=1
    m[y]=m[x]
    EE=[]
    for (a,b) in E:
        a2,b2=m[a],m[b]
        if a2!=b2: EE.append((a2,b2))
    return EE,nxt,m
def rem1(EE,a,b):
    out=list(EE)
    for i,(x,y) in enumerate(out):
        if {x,y}=={a,b}: del out[i]; return out
    raise ValueError((a,b,EE))
def cross(n,E,u,v,w,e):
    a,b=e
    Hm=rem1(E,a,b)
    E2,n2,m=contract(E,n,a,b)
    Tm=0 if True else None
    T1=Tc(n,E,u,v,w); T0=Tc(n,Hm,u,v,w); T2=Tc(n2,E2,m[u],m[v],m[w])
    D=sub(sub(T1,T0), mul({2:1},T2))
    # divide by t
    out={}
    for d,c in D.items():
        if d==0:
            if c!=0: return None   # not divisible
        else: out[d-1]=c
    return out
if __name__=='__main__':
    rnd=random.Random(2110)
    bad=0; tot=0; ex=[]
    for trial in range(600):
        n=rnd.choice([4,5,6])
        allE=[(i,j) for i in range(n) for j in range(i+1,n)]
        rnd.shuffle(allE); E=allE[:rnd.randint(n-1,min(len(allE),n+3))]
        if len(E)<2: continue
        u,v,w=rnd.sample(range(n),3)
        for e in E:
            C=cross(n,E,u,v,w,e)
            tot+=1
            if C is None:
                bad+=1
                if len(ex)<3: ex.append(('nondiv',n,E,(u,v,w),e))
                continue
            negs=[(d,x) for d,x in C.items() if x<0]
            if negs:
                bad+=1
                if len(ex)<3: ex.append(('neg',n,E,(u,v,w),e,negs[:3]))
    print(f'CROSS test: cases={tot} failures={bad}')
    for t in ex: print('  ',t)
