# -*- coding: utf-8 -*-
import os, random, importlib.util, json
from fractions import Fraction
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec=importlib.util.spec_from_file_location('rr',os.path.join(BASE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
S5=[(0,1,0,2),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,3)]
def c(p,k):
    p=rr.trim(p); return p[k] if k<len(p) else 0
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
def conn(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in E: par[f(a)]=f(b)
    return len({f(0),f(1),f(2),f(3)})==1
random.seed(23)
st={'cases':0,'P':0,'Q':0,'tau':0,'b':0,'x':0,'x_neg':0,'Ntop':0,'Rtop':0,'sub':0}
ex=[]
for n in [5,6,7]:
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    for tr in range(60):
        m=random.randint(n,min(len(pairs),n+3))
        E=sorted(random.sample(pairs,m))
        if not conn(n,E): continue
        N,X,R=rr.N_X_R(n,E,T4)
        P=rr.partition_polys(n,E,T4)
        Z=[]; 
        for p in PARTS:
            Z.append(P.get(p,[0]))
        ZB=[]
        for p in S5:
            ZB=rr.padd(ZB,P.get(p,[0]))
        Zsum=[]
        for v in Z: Zsum=rr.padd(Zsum,v)
        L=lap(n,E)
        V=list(range(n))
        def comp(s): return [i for i in V if i not in s]
        d2=lambda s: detF([[L[i][j] for j in s] for i in s])
        tau=detF([[L[i][j] for j in range(n-1)] for i in range(n-1)])
        Pv=d2({0,1}); Qv=d2({2,3})
        rows=comp({0,1}); cols=comp({2,3})
        xm=detF([[L[i][j] for j in cols] for i in rows])
        b=c(ZB,n-3); x=c(X,n-2)
        Ntop=c(N,2*n-4); Rtop=c(R,2*n-4)
        st['cases']+=1
        st['P']+= (Pv==c([0],0)+0)  # placeholder
        if xm==x: st['x']+=1
        if -xm==x: st['x_neg']+=1
        if Ntop==int(Pv*Qv)-int(tau)*b: st['Ntop']+=1
        if Rtop==int(Pv*Qv)-int(tau)*b-x*x: st['Rtop']+=1
        # also test P == #2comp(0 neq 1) via engine coeff of sum of parts with 0!=1
        ZnotX=[]
        for p in PARTS:
            if p[0]!=p[1]: ZnotX=rr.padd(ZnotX,P.get(p,[0]))
        if c(ZnotX,n-2)==int(Pv): st['P']+=1
        ZnotY=[]
        for p in PARTS:
            if p[2]!=p[3]: ZnotY=rr.padd(ZnotY,P.get(p,[0]))
        if c(ZnotY,n-2)==int(Qv): st['Q']+=1
        if len(ex)<6 and (x!=0 or Ntop!=0):
            ex.append((n,E,'Pv=%s Qv=%s tau=%s b=%s x=%s xm=%s Ntop=%s Rtop=%s'%(Pv,Qv,tau,b,x,xm,Ntop,Rtop)))
print(json.dumps(st))
for e in ex: print(e)
