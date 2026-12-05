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
def stats(n,E):
    P=rr.partition_polys(n,E,T4)
    N,X,R=rr.N_X_R(n,E,T4)
    ZnotX=[]; ZnotY=[]; ZB=[]; Zs=[]
    for pi in PARTS:
        v=P.get(pi,[0]); Zs=rr.padd(Zs,v)
        if pi[0]!=pi[1]: ZnotX=rr.padd(ZnotX,v)
        if pi[2]!=pi[3]: ZnotY=rr.padd(ZnotY,v)
        if pi[0]!=pi[1] and pi[2]!=pi[3] and pi!=D1 and pi!=D2: ZB=rr.padd(ZB,v)
    L=lap(n,E); V=list(range(n))
    tau=int(detF([[L[i][j] for j in range(n-1)] for i in range(n-1)]))
    comp=lambda s:[i for i in V if i not in s]
    I=comp({0,1}); J=comp({2,3})
    p=int(detF([[L[i][j] for j in J] for i in J]))
    q=int(detF([[L[i][j] for j in I] for i in I]))
    x=int(round(detF([[L[i][j] for j in J] for i in I])))
    b=c(ZB,n-3); xc=c(X,n-2); Ntop=c(N,2*n-4); Rtop=c(R,2*n-4)
    return dict(p=p,q=q,tau=tau,x=x,b=b,xc=xc,Ntop=Ntop,Rtop=Rtop,surplus=p*q-x*x,defect=tau*b)
random.seed(53)
cases=[]
# cycles with g1=g3=1
for n in [5,6,7,8,9]:
    E=[]
    for i in range(n): E.append((i,(i+1)%n))
    cases.append(('C%d'%n,n,sorted(set(tuple(sorted(e)) for e in E))))
def ladder(k):
    E=[]
    n=2*k
    for i in range(k):
        E.append((i,i+k))
        if i+1<k: E.append((i,i+1)); E.append((i+k,i+k+1))
    return n,E
for k in [3,4,5]:
    n,E=ladder(k); cases.append(('L%d'%k,n,E))
cases.append(('K4',4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]))
cases.append(('K33',6,[(i,3+j) for i in range(3) for j in range(3)]))
cases.append(('W5',6,[(0,i) for i in range(1,6)]+[(i,i%5+1) for i in range(1,6)]))
for tr in range(40):
    n=random.randint(5,7); pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    m=random.randint(n,min(len(pairs),n+3))
    E=sorted(random.sample(pairs,m))
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b_ in E: par[f(a)]=f(b_)
    if len({f(0),f(1),f(2),f(3)})==1: cases.append(('rand%d'%tr,n,E))
ok=0; eq=[]; bad=[]
for name,n,E in cases:
    try: s=stats(n,E)
    except Exception as e: continue
    ok+=1
    top=s['pq_ok'] if 'pq_ok' in s else None
    cond1 = s['surplus']>=0
    cond2 = s['surplus']>=s['defect']
    if s['surplus']==s['defect']: eq.append((name,n,s))
    if not cond2: bad.append((name,n,s))
    print(name,'n=%d'%n,'p=%d q=%d tau=%d x=%d b=%d surplus=%d defect=%d Ntop=%d Rtop=%d K4check=%s'%(s['p'],s['q'],s['tau'],s['x'],s['b'],s['surplus'],s['defect'],s['Ntop'],s['Rtop'],cond1 and cond2))
print('total',ok,'equal',len(eq),'defect>surplus',len(bad))
print('eq cases',[(e[0],e[2]['surplus'],e[2]['defect']) for e in eq][:10])
