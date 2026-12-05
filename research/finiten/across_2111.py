"""R2111: multivariate cross coefficient A_e of the corrected target.
T_c(H) = T_c(H-e) + x_e A_e + x_e^2 T_c(H/e).
Check A_e has nonneg coefficients in the OTHER edge weights (multivariate).
If yes, induction on |E| proves T_c >= 0 coefficient-wise (bucket form)."""
import random
from collections import defaultdict
from itertools import product
import sys
sys.path.insert(0,'.')
from poly3_2106 import polys

def forests_poly(n,E):
    """dict: mask -> 1 for each forest mask (for weight extraction)"""
    return None

def all_class_sums(n,E,S):
    """list over forest masks of (mask, indicator[S connected in mask])"""
    pass

def forests(n,E):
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

def conn(n,E,mk,S):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(a,b) in enumerate(E):
        if (mk>>i)&1:
            ra,rb=find(a),find(b)
            if ra!=rb: par[ra]=rb
    return len({find(x) for x in S})==1

def Tmult(n,E,u,v,w,monomials=None):
    """return dict monomial(tuple exponents) -> integer coefficient of T_c(H)"""
    FS=forests(n,E); m=len(E)
    def poly(pred):
        out=defaultdict(int)
        for mk in FS:
            if pred(mk):
                ex=[0]*m
                for i in range(m):
                    if (mk>>i)&1: ex[i]=1
                out[tuple(ex)]+=1
        return out
    Z=poly(lambda mk: True)
    Ruv=poly(lambda mk: conn(n,E,mk,{u,v}))
    Rvw=poly(lambda mk: conn(n,E,mk,{v,w}))
    Ruw=poly(lambda mk: conn(n,E,mk,{u,w}))
    D =poly(lambda mk: conn(n,E,mk,{u,v,w}))
    def mul(P,Q):
        R=defaultdict(int)
        for a,ca in P.items():
            for b,cb in Q.items(): R[tuple(x+y for x,y in zip(a,b))]+=ca*cb
        return R
    T=defaultdict(int)
    for mono,c in mul(Ruv,Rvw).items(): T[mono]+=c
    for mono,c in mul(Z,Ruw).items(): T[mono]+=c
    for mono,c in mul(Z,D).items(): T[mono]-=2*c
    return {k:v for k,v in T.items() if v}

def Ae(n,E,u,v,w,ei):
    """cross coefficient in x_{ei}: extract coefficient of x_ei^1 from T_c(H)"""
    T=Tmult(n,E,u,v,w)
    out={}
    for mono,c in T.items():
        if mono[ei]==1:
            k=list(mono); k[ei]=0
            out[tuple(k)]=c
    return out

if __name__=='__main__':
    rnd=random.Random(2111)
    tot=0; bad=0; ex=[]
    for trial in range(200):
        n=rnd.choice([4,5,6])
        allE=[(i,j) for i in range(n) for j in range(i+1,n)]
        rnd.shuffle(allE); E=allE[:rnd.randint(n-1,min(len(allE),n+2))]
        if len(E)<2: continue
        u,v,w=rnd.sample(range(n),3)
        for ei in range(len(E)):
            A=Ae(n,E,u,v,w,ei); tot+=1
            negs=[(k,c) for k,c in A.items() if c<0]
            if negs:
                bad+=1
                if len(ex)<3: ex.append((n,E,(u,v,w),E[ei],negs[:3]))
    print(f'A_e multivariate test: cases={tot} with negatives={bad}')
    for t in ex: print('  ',t)
