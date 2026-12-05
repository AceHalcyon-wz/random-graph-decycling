# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
# exact U_n from R1654: U_n = 2^{dk} c_k / [C(dk,2k)(2k-1)!!], F=(1-phi)^{-1/2}, B=xG'(B), phi=xG''(B)
def series_F(d,K):
    N=K+4
    Gp=[0.0]*(N+1); Gpp=[0.0]*(N+1)
    for j in range(d): Gp[j]=(j+1)*math.comb(d,j+1)/2**d
    for j in range(d-1): Gpp[j]=(j+2)*(j+1)*math.comb(d,j+2)/2**d
    def mul(a,b):
        c=[0.0]*(N+1)
        for i,x in enumerate(a):
            if x:
                for j in range(N+1-i):
                    if b[j]: c[i+j]+=x*b[j]
        return c
    def comp(coef,B):
        out=[0.0]*(N+1); p=[0.0]*(N+1); p[0]=1.0
        for cf in coef:
            if cf:
                for i in range(N+1): out[i]+=cf*p[i]
            p=mul(p,B)
        return out
    B=[0.0]*(N+1)
    for _ in range(4000):
        ph=comp(Gp,B); new=[0.0]*(N+1)
        for i in range(N): new[i+1]=ph[i]
        dif=max(abs(new[i]-B[i]) for i in range(N+1)); B=new
        if dif<1e-22: break
    phb=comp(Gpp,B); phi=[0.0]*(N+1)
    for i in range(N): phi[i+1]=phb[i]
    Ut=[0.0]*(N+1); cur=[0.0]*(N+1); cur[0]=1.0
    for n in range(1,N+1):
        cur=mul(cur,phi)
        for i in range(N+1): Ut[i]+=cur[i]/(2*n)
    F=[0.0]*(N+1); F[0]=1.0
    for n in range(1,N+1): F[n]=sum(i*Ut[i]*F[n-i] for i in range(1,n+1))/n
    return F
print('%2s %3s %3s %12s %12s %8s'%('d','n','k','U_exact','Ppf_meas(b1/b2)','ratio'))
for d in (4,3):
    K=60; F=series_F(d,K)
    for n in ([12,15,18,21,24,27,30,36,42,45,48,54,60] if d==4 else [16,20,28,36,44,52,60]):
        k=(d*n)//(2*d-2)
        if k>K: continue
        c_k=math.factorial(k)*F[k]
        U=2.0**(d*k)*c_k/(math.comb(d*k,2*k)*math.prod(range(2*k-1,0,-2)))
        print('%2d %3d %3d %12.6f'%(d,n,k,U))
