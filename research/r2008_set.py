# -*- coding: utf-8 -*-
# SET construction for CM pf sets: E X_pf = ((d-2)k)!/(dn-1)!! * k![z^k](1-s)^{-1/2},
# s(z) = z (d)_2 (1+tau)^{d-2}, tau = d z (1+tau)^{d-1}.
import json, math
from mpmath import mp, mpf, log, exp, loggamma
mp.dps=60
def tau_coefs(d,K):
    # tau_m = d^m/m * C(m(d-1), m-1)  (exact integers)
    out=[]; 
    for m in range(1,K+1):
        import math as _m
        out.append(mpf(d**m)/mpf(m)*mpf(_m.comb(m*(d-1), m-1)))
    return out
def mul(A,B,K):
    C=[mpf(0)]*(K+1)
    for i,a in enumerate(A):
        if a==0: continue
        for j,b in enumerate(B):
            if i+j>K: break
            if b!=0: C[i+j]+=a*b
    return C
def pow_small(base,e,K):
    R=[mpf(1)]+[mpf(0)]*K
    for _ in range(e): R=mul(R,base,K)
    return R
def solve(d,n):
    k=n*d//(2*d-2)
    K=k
    tau=[mpf(0)]+tau_coefs(d,K)          # tau_0 = 0
    one_plus=[mpf(1)]+tau[1:]            # 1+tau
    p=pow_small(one_plus,d-2,K)          # (1+tau)^{d-2}
    s=[mpf(0)]*(K+1)
    for m in range(1,K+1): s[m]=mpf(d*(d-1))*p[m-1]
    # D = 1/(1-s)
    D=[mpf(0)]*(K+1); D[0]=mpf(1)
    for m in range(1,K+1):
        D[m]=sum(s[i]*D[m-i] for i in range(1,m+1))
    # sp = s'
    sp=[mpf(m)*s[m] for m in range(1,K+1)]+[mpf(0)]
    # L' = -sp*D  => L_m = -(1/m)[sp D]_{m-1}
    spD=mul(sp,D,K)
    L=[mpf(0)]*(K+1)
    for m in range(1,K+1): L[m]=-spD[m-1]/mpf(m)
    # B = exp(-L/2)
    W=[-L[m]/2 for m in range(K+1)]
    B=[mpf(0)]*(K+1); B[0]=mpf(1)
    for m in range(1,K+1):
        B[m]=sum(mpf(i)*W[i]*B[m-i] for i in range(1,m+1))/mpf(m)
    # log E X
    ln_ratio=loggamma((d-2)*k+1)-(loggamma(d*n+1)-(mpf(d*n)/2)*log(2)-loggamma(mpf(d*n)/2+1))
    lnC = loggamma(mpf(n)+1)-loggamma(mpf(k)+1)-loggamma(mpf(n-k)+1)
    lnEX=lnC+ln_ratio+loggamma(k+1)+log(B[k])
    return k,lnEX,B[k]
mc=json.load(open('logs/r2006_cm_cmp.json'))
print('--- validation against MC totals ---')
for key,v in mc.items():
    n,d=map(int,key.split('_')); k,lnEX,Bk=solve(d,n)
    pred=float(exp(lnEX))
    print('n=%2d d=%d k=%2d  MC tot %.4f  SET %.4f  ratio %.4f'%(n,d,k,v['mc_tot'],pred,pred/v['mc_tot']))
print('--- asymptotics ---')
res=[]
for d in (4,3):
    rows=[]
    for n in range(12 if d==4 else 16, 301, 12):
        k,lnEX,Bk=solve(d,n); rows.append((n,k,float(lnEX)))
        print('d=%d n=%3d k=%3d lnEX/n=%.5f'%(d,n,k,float(lnEX)/n))
    res.append((d,rows))
json.dump({str(d):rows for d,rows in res},open('logs/r2008_set.json','w'))
