# -*- coding: utf-8 -*-
"""R1697e: candidate EXACT binomial formula for Sigma = [z^s](1+tau)^m.
Conjecture: [z^s](1+tau)^m = (m/s) d^s C(m+s(d-1)-1, s-1)."""
import sys, math
from math import log, lgamma, exp, factorial
sys.stdout.reconfigure(encoding='utf-8')
from fractions import Fraction as F
def series_tau(d, N):
    # tau = d z (1+tau)^{d-1}; compute coefficients via formal power series iteration
    # tau = sum_{k>=1} t_k z^k ; use recursive formula from Lagrange: [z^k]tau = (1/k)[t^{k-1}] (d(1+t)^{d-1})^k
    t=[F(0)]*(N+1)
    for k in range(1,N+1):
        # (d(1+t)^{d-1})^k : coefficient of t^{k-1} = d^k * C(k(d-1), k-1)
        from math import comb
        t[k]=F(comb(k*(d-1), k-1)*d**k, k)
    return t
def compose_pow_direct(d, m, s):
    # exact [z^s](1+tau)^m by series arithmetic with Fractions
    N=s
    t=series_tau(d,N)
    # build 1+tau series truncated at degree N
    f=[F(0)]*(N+1); f[0]=F(1)
    for i in range(1,N+1): f[i]=t[i]
    # power via repeated multiplication (m small)
    def mul(a,b):
        c=[F(0)]*(N+1)
        for i,ai in enumerate(a):
            if ai==0: continue
            for j,bj in enumerate(b):
                if i+j>N: break
                if bj: c[i+j]+=ai*bj
        return c
    res=[F(0)]*(N+1); res[0]=F(1)
    for _ in range(m): res=mul(res,f)
    return res[s]
def formula(d,m,s):
    from math import comb
    if s==0: return F(1)
    return F(m,s)*F(d**s)*F(comb(m+s*(d-1)-1, s-1))
print('test: [z^s](1+tau)^m  vs  (m/s) d^s C(m+s(d-1)-1, s-1)')
bad=0
for d in (3,4,5):
    for m in (1,2,3,4,6,8):
        for s in (0,1,2,3,4,5,6,7,8):
            if s==0:
                direct=F(1); fo=F(1)
            else:
                direct=compose_pow_direct(d,m,s); fo=formula(d,m,s)
            ok = (direct==fo)
            if not ok:
                bad+=1
                print('  MISMATCH d=%d m=%d s=%d direct=%s formula=%s'%(d,m,s,direct,fo))
print('mismatches:',bad)
print()
print('larger spot checks (integer arithmetic, m up to 20):')
for d,m,s in ((4,18,7),(4,18,20),(3,20,13),(5,10,15),(4,30,40)):
    direct=compose_pow_direct(d,m,s); fo=formula(d,m,s)
    print('  d=%d m=%d s=%d  equal=%s'%(d,m,s,direct==fo))
