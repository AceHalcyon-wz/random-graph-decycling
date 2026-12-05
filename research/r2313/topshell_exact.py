# -*- coding: utf-8 -*-
"""Independent exact verification of every ingredient of R2318-A(i):
 (1) det(L+tD) coefficient expansion = 3*tau*t + 2(a+b+c)t^2 + n3*t^3   [matrix-forest with masses]
 (2) det L[V\{u,v,w}] = n3,  det L[r] = tau,  det L[V\{i,j}] = tau*R_ij [Cramer + Jacobi]
 (3) 3x3 algebra: e2(K)=3D, tr K=2P, Q=1/D  [sympy]
Uses exact rational arithmetic (sympy) and forest enumeration (finfo).
"""
import sys, random
import sympy as sp
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
from matching_cert import finfo

def counts(H,nv,terms=(0,1,2)):
    info={}
    for m in range(1<<len(H)):
        r=finfo(m,H,nv,terms)
        if r is not None: info[m]=r
    cnt={}
    for m,(cl,comp) in info.items():
        cnt[(cl,m.bit_count())]=cnt.get((cl,m.bit_count()),0)+1
    z=lambda cl,r: cnt.get((cl,r),0)
    return z('a',nv-2),z('b',nv-2),z('c',nv-2),z('n',nv-3),z('e',nv-1)

def lap(H,nv):
    L=sp.zeros(nv,nv)
    for i,j in H:
        L[i,i]+=1; L[j,j]+=1; L[i,j]-=1; L[j,i]-=1
    return L

def minor(L,keep):
    return L.extract(keep,keep).det()

def R_exact(L,nv,i,j):
    # solve L x = e_i - e_j with x_j = 0 (ground j), R = x_i
    A=L.copy(); b=sp.zeros(nv,1)
    b[i]=1; b[j]=-1
    A.row_del(j); A.col_del(j); b.row_del(j)
    x=A.LUsolve(b)
    # x_i is the i-th entry among kept indices
    kept=[v for v in range(nv) if v!=j]
    return sp.simplify(x[kept.index(i)])

random.seed(99)
# 3x3 algebra symbolic certificate
p,q,r,t=sp.symbols('p q r t')
K=sp.Matrix([[p+q,-p,-q],[-p,p+r,-r],[-q,-r,q+r]])
e2=sp.expand(K.extract([0,1],[0,1]).det()+K.extract([0,2],[0,2]).det()+K.extract([1,2],[1,2]).det())
tr=sp.expand(K.trace())
D=sp.expand(p*q+q*r+r*p); P=p+q+r
assert sp.simplify(e2-3*D)==0 and sp.simplify(tr-2*P)==0
x=(q+r)/D; y=(p+r)/D; z=(p+q)/D
Q=sp.simplify(x*y+y*z+z*x-(x+y+z)**2/4)
print('3x3 algebra: e2=3D, tr=2P, Q=',sp.simplify(Q),flush=True)

tested=0; bad=0
for trial in range(25):
    nv=random.choice([5,6,7])
    pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    H=random.sample(pairs, random.randint(nv, min(len(pairs),12)))
    a,b,c,n3,tau=counts(H,nv)
    if tau==0: continue
    L=lap(H,nv)
    u,v,w=0,1,2
    keepT=[k for k in range(nv) if k not in (u,v,w)]
    keep_u=[k for k in range(nv) if k!=u]
    dSS=sp.Integer(minor(L,keepT)) if len(keepT)>1 else sp.Integer(1)
    dU=sp.Integer(minor(L,keep_u))
    ok = (dSS==n3 and dU==tau)
    # 2-forest determinants vs tau * R
    for (i,j) in [(0,1),(1,2),(0,2)]:
        keep=[k for k in range(nv) if k not in (i,j)]
        dij=sp.Integer(minor(L,keep)) if len(keep)>1 else sp.Integer(1)
        Rij=R_exact(L,nv,i,j)
        if sp.simplify(dij - tau*Rij)!=0: ok=False
    # mass determinant coefficients
    Dg=sp.diag(*[1 if k in (0,1,2) else 0 for k in range(nv)])
    tt=sp.symbols('t')
    M=(L+tt*Dg).det()
    M=sp.expand(M)
    coeffs=[sp.expand(M).coeff(tt,k) for k in range(4)]
    ok = ok and coeffs[0]==0 and coeffs[1]==3*tau and coeffs[2]==2*(a+b+c) and coeffs[3]==n3
    tested+=1
    if not ok:
        bad+=1; print('FAIL',nv,H,a,b,c,n3,tau,dSS,dU,coeffs,flush=True)
print('tested',tested,'bad',bad,flush=True)
