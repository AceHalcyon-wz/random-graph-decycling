# -*- coding: utf-8 -*-
# verify matrix-forest determinant form Z_G(t) = t^n det(L + t^-1 I) (weighted) and top-coefficient bookkeeping
import random
from fractions import Fraction as Q
def detQ(M):
    A=[[Q(x) for x in row] for row in M]; n=len(A); s=Q(1)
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
def Zmf(n,E,w,t):
    # t^n det(L + (1/t) I)
    L=[[Q(0)]*n for _ in range(n)]
    for (i,j),ww in zip(E,w):
        L[i][i]+=ww; L[j][j]+=ww; L[i][j]-=ww; L[j][i]-=ww
    M=[[L[i][j]+(Q(1)/t if i==j else Q(0)) for j in range(n)] for i in range(n)]
    return (t**n)*detQ(M)
def Zenum(n,E,w,t):
    m=len(E); s=Q(0)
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
            wt=Q(1); d=0
            for k in range(m):
                if mask>>k&1: wt*=w[k]; d+=1
            s+=wt*(t**d)
    return s
random.seed(9); bad=0; tot=0
for trial in range(12):
    n=random.randint(4,7)
    allpairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allpairs)
    E=sorted(allpairs[:random.randint(n-1,len(allpairs))])
    w=[Q(random.randint(1,5),random.randint(1,3)) for _ in E]
    for t in [Q(1),Q(2),Q(3),Q(1,2)]:
        tot+=1
        if Zmf(n,E,w,t)!=Zenum(n,E,w,t): bad+=1; print('FAIL',n,E,t)
print('matrix-forest checks',tot,'fails',bad)

