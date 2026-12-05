# -*- coding: utf-8 -*-
from fractions import Fraction
from math import comb, factorial, log, lgamma
import sys
sys.path.insert(0,'research')
import r2001_cmformula2 as M
d=4
def tau_series(N):
    def mul(a,b):
        q=[Fraction(0)]*N
        for i,x in enumerate(a):
            if not x: continue
            for j,y in enumerate(b):
                if i+j<N: q[i+j]+=x*y
        return q
    def one_plus(t,p):
        res=[Fraction(0)]*N; pw=[Fraction(1)]+[Fraction(0)]*(N-1)
        for j in range(p+1):
            c=comb(p,j)
            for i in range(N): res[i]+=c*pw[i]
            pw=mul(pw,t)
        return res
    tau=[Fraction(0)]*N
    for it in range(500):
        p=one_plus(tau,d-1)
        new=[Fraction(0)]*N
        for i in range(N-1): new[i+1]=d*p[i]
        if new==tau: break
        tau=new
    return tau
def ZT(n,L):
    k=n*d//(2*d-2); s=k-L; N=s+2
    tau=tau_series(N)
    cs=[d*(d-1)*comb(d-2,a) for a in range(d-1)]
    def mul(a,b):
        q=[Fraction(0)]*N
        for i,x in enumerate(a):
            if not x: continue
            for j,y in enumerate(b):
                if i+j<N: q[i+j]+=x*y
        return q
    F=[Fraction(0)]*N; pw=[Fraction(1)]+[Fraction(0)]*(N-1)
    for a,c in enumerate(cs):
        for i in range(N): F[i]+=c*pw[i]
        pw=mul(pw,tau)
    Phi=[Fraction(1)]+[Fraction(0)]*(N-1)
    for _ in range(L): Phi=mul(Phi,F)
    return comb(n-L,s)*factorial(s)*Phi[s]
def lfact(x): return lgamma(x+1.0)
for n in (6,9,12,15):
    k=n*d//(2*d-2)
    z=ZT(n,3)
    lz=log(float(z))
    lnum=lfact((d-2)*k)-M.log_dbld(d*n)+lz+log(comb(n,3)*factorial(2)//2)
    print('n=%2d k=%2d Z_T=%.6g  E Y_3 (dir)=%.6g   module=%.6g'%(n,k,float(z),__import__('math').exp(lnum),M.EX_l(d,n,3)))
    print('   module log_coef_z=%.6g   direct log coef=%.6g'%(M.log_coef_z(M.phi_coefs(d,3),3,k-3,d), log(float(z/(comb(n-3,k-3)*factorial(k-3))))))
