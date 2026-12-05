# -*- coding: utf-8 -*-
# find formula for x/tau in terms of effective resistances
import os, random
from fractions import Fraction as Q
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
def detI(A):
    A=[[Q(x) for x in row] for row in A]; n=len(A); s=Q(1)
    for i in range(n):
        p=None
        for r in range(i,n):
            if A[r][i]!=0: p=r; break
        if p is None: return Q(0)
        if p!=i: A[i],A[p]=A[p],A[i]; s=-s
        s*=A[i][i]; inv=Q(1)/A[i][i]
        for r in range(i+1,n):
            f=A[r][i]*inv
            if f!=0:
                for c in range(i,n): A[r][c]-=f*A[i][c]
    return s
def forests(n,E,w):
    m=len(E); out=[]
    for mask in range(1<<m):
        par=list(range(n)); ok=True
        for k in range(m):
            if mask>>k&1:
                a,b=E[k]
                def f(x):
                    while par[x]!=x: par[x]=par[par[x]]; x=par[x]
                    return x
                ra,rb=f(a),f(b)
                if ra==rb: ok=False; break
                par[ra]=rb
        if ok:
            wt=Q(1)
            for k in range(m):
                if mask>>k&1: wt*=w[k]
            out.append((mask,wt))
    return out
D1=(0,1,0,1); D2=(0,1,1,0)
def part4(n,E,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for k in range(len(E)):
        if mask>>k&1:
            a,b=E[k]; par[f(a)]=f(b)
    lab={}; out=[]
    for i in range(4):
        r=f(i)
        if r not in lab: lab[r]=len(lab)
        out.append(lab[r])
    return tuple(out)
def quants(n,E,w):
    F=forests(n,E,w)
    p=q=x=b=tau=Q(0)
    for mask,wt in F:
        deg=bin(mask).count('1'); pi=part4(n,E,mask)
        if deg==n-1: tau+=wt
        if deg==n-2:
            if pi[0]!=pi[1]: p+=wt
            if pi[2]!=pi[3]: q+=wt
            if pi[0]!=pi[1] and pi[2]!=pi[3]:
                if pi==D1: x+=wt
                elif pi==D2: x-=wt
        if deg==n-3:
            if pi[0]!=pi[1] and pi[2]!=pi[3] and pi!=D1 and pi!=D2: b+=wt
    return p,q,x,b,tau
def resist(n,E,w):
    L=[[Q(0)]*n for _ in range(n)]
    for (a,bb),ww in zip(E,w):
        L[a][a]+=ww; L[bb][bb]+=ww; L[a][bb]-=ww; L[bb][a]-=ww
    # pseudoinverse: use L + J/n
    M=[[L[i][j]+Q(1,n) for j in range(n)] for i in range(n)]
    # invert M by Gauss-Jordan
    A=[[Q(x) for x in row]+[Q(1 if i==j else 0) for j in range(n)] for i,row in enumerate(M)]
    for i in range(n):
        p=next(r for r in range(i,n) if A[r][i]!=0)
        A[i],A[p]=A[p],A[i]; piv=A[i][i]
        A[i]=[v/piv for v in A[i]]
        for r in range(n):
            if r!=i and A[r][i]!=0:
                f=A[r][i]; A[r]=[aa-f*bb for aa,bb in zip(A[r],A[i])]
    Minv=[row[n:] for row in A]
    # L^+ = Minv - (1/n) J?  since M = L + J/n, M^-1 = L^+ + (1/n)J? check: (L+J/n)(L^+ + J/n) = L L^+ + 0 + ... => I - J/n + J/n = I (since L J = 0 and J L^+ = 0)
    Lp=[[Minv[i][j]-Q(1,n) for j in range(n)] for i in range(n)]
    R={}
    for i in range(n):
        for j in range(n):
            R[(i,j)]=Lp[i][i]+Lp[j][j]-2*Lp[i][j]
    return R
random.seed(7)
tests=[]
tests.append((4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]))
tests.append((5,[(0,1),(1,2),(2,3),(3,4),(4,0)]))
tests.append((5,[(0,1),(0,2),(1,2),(1,3),(2,3),(3,4),(2,4)]))
tests.append((6,[(0,1),(0,2),(1,3),(2,3),(3,4),(4,5)]))
rows=[]
for n,E in tests:
    for trial in range(3):
        w=[Q(random.randint(1,5),random.randint(1,3)) for _ in E]
        p,q,x,b,tau=quants(n,E,w); R=resist(n,E,w)
        u,v,a,bb=0,1,2,3
        def rr(i,j): return R[(i,j)]
        cand={
         'C1':(rr(u,a)+rr(v,bb)-rr(u,bb)-rr(v,a))/2,
         'C2':(rr(u,a)+rr(v,bb)-rr(u,v)-rr(a,bb))/2,
         'C3':(rr(u,v)+rr(a,bb)-rr(u,bb)-rr(v,a))/2,
         'C4':(rr(u,v)+rr(a,bb)-rr(u,a)-rr(v,bb))/2,
         'C5':(rr(u,bb)+rr(v,a)-rr(u,a)-rr(v,bb))/2,
        }
        xt=x/tau
        rows.append((n,xt,{k:v for k,v in cand.items()}, p/tau, q/tau, b/tau))
for row in rows:
    n,xt,c,pt,qt,bt=row
    print('n',n,'x/tau',xt)
    for k,v in c.items(): print('   ',k,v)

