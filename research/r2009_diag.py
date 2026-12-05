# -*- coding: utf-8 -*-
import math
from fractions import Fraction as F
def series_up_to(d,kmax):
    # exact integer tau_m = d^m/m*C(m(d-1),m-1)
    tau=[0]+[F(d**m, m)*math.comb(m*(d-1), m-1) for m in range(1,kmax+1)]
    return tau
def mul(A,B,K):
    C=[F(0)]*(K+1)
    for i,a in enumerate(A):
        if a==0: continue
        for j in range(min(len(B),K+1-i)):
            if B[j]!=0: C[i+j]+=a*B[j]
    return C
def solve_frac(d,k):
    K=k
    tau=series_up_to(d,K)
    one=[F(1)]+tau[1:]
    p=[F(1)]+[F(0)]*K
    for _ in range(d-2): p=mul(p,one,K)
    s=[F(0)]*(K+1)
    for m in range(1,K+1): s[m]=d*(d-1)*p[m-1]
    # ln(1-s)
    D=[F(0)]*(K+1); D[0]=F(1)
    for m in range(1,K+1): D[m]=sum(s[i]*D[m-i] for i in range(1,m+1))
    sp=[m*s[m] for m in range(1,K+1)]+[F(0)]
    spD=mul(sp,D,K)
    L=[F(0)]*(K+1)
    for m in range(1,K+1): L[m]=-spD[m-1]/m
    U=[L[m]/2 for m in range(K+1)]      # U = -ln(1-s)/2
    # B=(1-s)^{-1/2}=exp(U)
    B=[F(0)]*(K+1); B[0]=F(1)
    for m in range(1,K+1):
        # m*B_m = sum_{i=1..m} i*U_i*B_{m-i}
        B[m]=sum(i*U[i]*B[m-i] for i in range(1,m+1))/m
    return k,tau,s,U,B
for (d,n) in ((4,12),(4,15),(3,8)):
    k=n*d//(2*d-2)
    kk,tau,s,U,B=solve_frac(d,k)
    dbl=float(math.prod(range(1, d*n, 2)))   # (dn-1)!!
    ratio=math.factorial((d-2)*k)/dbl
    cs=math.factorial(k)
    print('d=%d n=%d k=%d ratio=%.4e'%(d,n,k,ratio))
    print('   U coefs:', [int(c) for c in U[1:min(k,8)+1]])
    print('   B coefs:', [int(c) for c in B[1:min(k,6)+1]])
    print('   single(EGF)=%.5f  total(EGF)=%.5f'%(ratio*cs*float(U[k]), ratio*cs*float(B[k])))
