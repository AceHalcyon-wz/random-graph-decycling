# -*- coding: utf-8 -*-
# r2021_cm_ratio.py : R1650 精确恒等式的数值实现，求 CM raw 二阶矩比率的渐近常数
import math
from math import lgamma, log, exp

def ldfact_half(x):  # ln((2k-1)!!) where x=2k
    k=x//2
    return lgamma(2*k+1)-lgamma(k+1)-k*log(2.0)

def lnQ(n,d,m,t):
    # 四块：0=R (n-2m+t), 1=B\B' (m-t), 2=B∩B' (t), 3=B'\B (m-t)
    nb=[n-2*m+t, m-t, t, m-t]
    s=[d*x for x in nb]
    N=d*n
    tot=None
    jmax=min(s[1],s[3])
    terms=[]
    for j in range(0,jmax+1):
        R=s[1]+s[2]+s[3]-2*j
        if s[0]-R<0: continue
        if (s[0]-R)%2: continue
        lt=lgamma(s[1]+1)+lgamma(s[3]+1)-lgamma(j+1)-lgamma(s[1]-j+1)-lgamma(s[3]-j+1)
        lt+=lgamma(s[0]+1)-lgamma(s[0]-R+1)+ldfact_half(s[0]-R)
        terms.append(lt)
    mx=max(terms)
    return -ldfact_half(N)+mx+log(sum(exp(x-mx) for x in terms))

def lnw(n,m,t):
    nm=n-m
    return (lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1)
            + lgamma(nm+1)-lgamma(m-t+1)-lgamma(nm-m+t+1)
            - (lgamma(n+1)-lgamma(m+1)-lgamma(nm+1)))

def lnp(n,d,k,m):
    # R1648: p = 2^{dm}(dk)!(dn/2)!/(k!(dn)!)
    return d*m*log(2.0)+lgamma(d*k+1)+lgamma(d*n/2.0+1)-lgamma(k+1)-lgamma(d*n+1)

def ratio_raw(n,d):
    k=n*d//(2*d-2); m=n-k
    lp=lnp(n,d,k,m)
    mx=-1e18; terms=[]
    for t in range(max(0,2*m-n), m+1):
        v=lnw(n,m,t)+lnQ(n,d,m,t)-2*lp
        terms.append((t,v)); mx=max(mx,v)
    S=sum(exp(v-mx) for t,v in terms)
    return exp(mx+log(S)), max(terms,key=lambda p:p[1])

for n in [12,15,18,21,24,27,30,33,36,42,48,54,60,72,90,120,150,180,210,240,300]:
    r,peak=ratio_raw(n,4)
    print('n=%3d ratio_raw_CM=%.6f  peak t/n=%.4f (u=b^2=%.4f) t*=%d'%(n,r,peak[0]/n,1.0/9,peak[0]))
