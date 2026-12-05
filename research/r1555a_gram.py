# -*- coding: utf-8 -*-
# Verify: p=tau R_uv, q=tau R_ab, x=tau<F1,F2>, b=tau det(F^T H F), bordered det = b, pq-x^2=tau b
import os, random
from fractions import Fraction as Q
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
def inverse(M):
    n=len(M); A=[[Q(M[i][j]) for j in range(n)]+[Q(1 if i==j else 0) for j in range(n)] for i in range(n)]
    for i in range(n):
        p=next(r for r in range(i,n) if A[r][i]!=0); A[i],A[p]=A[p],A[i]
        piv=A[i][i]; A[i]=[v/piv for v in A[i]]
        for r in range(n):
            if r!=i and A[r][i]!=0:
                f=A[r][i]; A[r]=[aa-f*bb for aa,bb in zip(A[r],A[i])]
    return [row[n:] for row in A]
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
    F=forests(n,E,w); p=q=x=b=tau=Q(0)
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
random.seed(2026)
fails={}
def chk(name,cond,info):
    if not cond:
        fails.setdefault(name,[]).append(info)
tests=[(4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]),
       (5,[(0,1),(1,2),(2,3),(3,4),(4,0)]),
       (5,[(0,1),(0,2),(1,2),(1,3),(2,3),(2,4),(3,4)]),
       (6,[(0,1),(0,2),(1,3),(2,3),(3,4),(4,5)]),
       (6,[(0,2),(0,3),(1,3),(1,4),(2,4),(3,4),(3,5),(4,5)]),
       (7,[(0,1),(0,2),(1,2),(2,3),(3,4),(4,5),(5,6),(0,6),(2,5)])]
ncases=0
for n,E in tests:
    for trial in range(4):
        if trial==0: w=[Q(1)]*len(E)
        else: w=[Q(random.randint(1,7),random.randint(1,4)) for _ in E]
        p,q,x,b,tau=quants(n,E,w)
        if tau==0: continue
        # Laplacian
        L=[[Q(0)]*n for _ in range(n)]
        for (i,j),ww in zip(E,w):
            L[i][i]+=ww; L[j][j]+=ww; L[i][j]-=ww; L[j][i]-=ww
        u,v,a,bb=0,1,2,3
        # root bb : reduced Laplacian
        Vh=[i for i in range(n) if i!=bb]
        Lh=[[L[i][j] for j in Vh] for i in Vh]
        H=inverse(Lh)
        idx={vv:k for k,vv in enumerate(Vh)}
        def Rres(i,j):
            if i not in idx and j not in idx: return Q(0)
            if i not in idx: return H[idx[j]][idx[j]]
            if j not in idx: return H[idx[i]][idx[i]]
            return H[idx[i]][idx[i]]+H[idx[j]][idx[j]]-2*H[idx[i]][idx[j]]
        # F1=e_u-e_v, F2=e_a
        F1=[Q(0)]*len(Vh); F1[idx[u]]+=1; F1[idx[v]]-=1
        F2=[Q(0)]*len(Vh); F2[idx[a]]+=1
        def ip(X,Y): return sum(X[i]*H[i][j]*Y[j] for i in range(len(Vh)) for j in range(len(Vh)))
        g11=ip(F1,F1); g12=ip(F1,F2); g22=ip(F2,F2)
        ncases+=1
        chk('p=tau Ruv', p==tau*Rres(u,v), (n,E,[str(z) for z in w],str(p),str(tau*Rres(u,v))))
        chk('q=tau Rab', q==tau*Rres(a,bb), (n,E,[str(z) for z in w],str(q),str(tau*Rres(a,bb))))
        chk('x=tau<F1,F2>', x==tau*g12, (n,E,[str(z) for z in w],str(x),str(tau*g12)))
        chk('b=tau det(F^T H F)', b==tau*(g11*g22-g12*g12), (n,E,[str(z) for z in w],str(b),str(tau*(g11*g22-g12*g12))))
        chk('pq-x2=tau b', p*q-x*x==tau*b, (n,E,[str(z) for z in w],str(p*q-x*x),str(tau*b)))
        # bordered determinant check: [[Lh, F1 F2],[F1^T,0,0],[F2^T,0,0]]
        m=len(Vh)
        B=[[Q(0)]*(m+2) for _ in range(m+2)]
        for i in range(m):
            for j in range(m): B[i][j]=Lh[i][j]
            B[i][m]=F1[i]; B[i][m+1]=F2[i]; B[m][i]=F1[i]; B[m+1][i]=F2[i]
        chk('bordered det = b', detQ(B)==b, (n,E,[str(z) for z in w],str(detQ(B)),str(b)))
print('cases',ncases)
for k,v in fails.items(): print('FAIL',k,'count',len(v),'sample',v[0])
if not fails: print('ALL PASS')

