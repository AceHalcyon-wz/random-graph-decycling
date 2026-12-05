# -*- coding: utf-8 -*-
import os, random, importlib.util, json
from fractions import Fraction
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec=importlib.util.spec_from_file_location('rr',os.path.join(BASE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
D1=(0,1,0,1); D2=(0,1,1,0)
def c(p,k):
    p=rr.trim(p); return p[k] if k<len(p) else 0
def conn(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in E: par[f(a)]=f(b)
    return len({f(0),f(1),f(2),f(3)})==1
def lap(n,E):
    L=[[0]*n for _ in range(n)]
    for a,b in E:
        L[a][a]+=1; L[b][b]+=1; L[a][b]-=1; L[b][a]-=1
    return L
def detF(M):
    m=len(M)
    if m==0: return Fraction(1)
    A=[[Fraction(M[i][j]) for j in range(m)] for i in range(m)]
    d=Fraction(1)
    for i in range(m):
        piv=None
        for r in range(i,m):
            if A[r][i]!=0: piv=r; break
        if piv is None: return Fraction(0)
        if piv!=i: A[i],A[piv]=A[piv],A[i]; d=-d
        d*=A[i][i]; inv=A[i][i]
        for r in range(i+1,m):
            f=A[r][i]/inv
            if f:
                for cc in range(i,m): A[r][cc]-=f*A[i][cc]
    return d
def sub(M,idx): return [[M[i][j] for j in idx] for i in idx]
random.seed(41)
st={'cases':0,'pA':0,'pB':0,'qA':0,'qB':0,'xtop':0,'Ntop':0,'Rtop':0,'Rtopsign_bad':0}
ex=[]
for n in [5,6,7]:
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    for tr in range(80):
        m=random.randint(n,min(len(pairs),n+3))
        E=sorted(random.sample(pairs,m))
        if not conn(n,E): continue
        P=rr.partition_polys(n,E,T4)
        N,X,R=rr.N_X_R(n,E,T4)
        p=c(rr.__dict__.get('_x',[]),0)
        ZnotX=[]; ZnotY=[]; ZB=[]; Zs=[]
        for pi in PARTS:
            v=P.get(pi,[0]); Zs=rr.padd(Zs,v)
            if pi[0]!=pi[1]: ZnotX=rr.padd(ZnotX,v)
            if pi[2]!=pi[3]: ZnotY=rr.padd(ZnotY,v)
            if pi[0]!=pi[1] and pi[2]!=pi[3] and pi!=D1 and pi!=D2: ZB=rr.padd(ZB,v)
        L=lap(n,E); V=list(range(n))
        tau=int(detF(sub(L,V[:-1])))
        comp=lambda s:[i for i in V if i not in s]
        pB=int(detF(sub(L,comp({0,1})))); qB=int(detF(sub(L,comp({2,3}))))
        xm=int(round(detF([[L[i][j] for j in comp({2,3})] for i in comp({0,1})])))
        p= c(ZnotX,n-2); q=c(ZnotY,n-2); b=c(ZB,n-3); x=c(X,n-2)
        Ntop=c(N,2*n-4); Rtop=c(R,2*n-4)
        st['cases']+=1
        st['pA']+= (p==pB); st['qA']+= (q==qB)
        st['xtop']+= (x==xm)
        if p!=0 and q!=0:
            st['pB']+=1
            st['Ntop']+= (Ntop==p*q-tau*b)
            st['Rtop']+= (Rtop==p*q-tau*b-x*x)
            if p*q-tau*b-x*x<0 and len(ex)<5: ex.append(('neg',n,E,p,q,tau,b,x))
print(json.dumps(st))
for e in ex: print(e)
