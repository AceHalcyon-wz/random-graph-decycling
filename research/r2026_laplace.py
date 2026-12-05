# -*- coding: utf-8 -*-
# r2023_cm_ratio_big2.py : 更大 n，确定 gap=2-ratio 的幂次与极限
import math, json, time
from math import lgamma, log, exp
def ldfact_half(x):
    k=x//2
    return lgamma(2*k+1)-lgamma(k+1)-k*log(2.0)
def lnQ(n,d,m,t):
    nb=[n-2*m+t, m-t, t, m-t]; s=[d*x for x in nb]; N=d*n
    jmax=min(s[1],s[3]); terms=[]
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
    return (lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1)+lgamma(nm+1)-lgamma(m-t+1)-lgamma(nm-m+t+1)
            -(lgamma(n+1)-lgamma(m+1)-lgamma(nm+1)))
def lnp(n,d,k,m):
    return d*m*log(2.0)+lgamma(d*k+1)+lgamma(d*n/2.0+1)-lgamma(k+1)-lgamma(d*n+1)
def ratio_raw(n,d):
    k=n*d//(2*d-2); m=n-k; lp=lnp(n,d,k,m)
    mx=-1e18; terms=[]
    for t in range(max(0,2*m-n), m+1):
        v=lnw(n,m,t)+lnQ(n,d,m,t)-2*lp
        terms.append(v); mx=max(mx,v)
    return exp(mx+log(sum(exp(v-mx) for v in terms)))

import json
# (a) d=3 的极限
print('--- d=3 ---')
for n in [16,40,100,200,400,800,1600,3200,6400]:
    n=n  # d=3 要求 n 可被 4 整除
    if n%4: continue
    r=ratio_raw(n,3)
    print('n=%5d ratio=%.8f  K3-K=%.6f  gap*n=%.4f'%(n,r,1.1339-r,(1.1339-r)*n))
# (b) d=4 的 Laplace 分解：C_peak 与曲率 kappa
print('--- d=4 Laplace ---')
def peak(d,n,t):
    k=int(n*d/(2*d-2)); m=n-k
    lp=lnp(n,d,k,m)
    return lnQ(n,d,m,t)-2*lp
for n in [600,3000,12000]:
    k=int(n*4/6); m=n-k
    lp=lnp(n,4,k,m)
    u=b=1.0/3.0
    tstar=int(round(b*b*n))
    C=math.exp(peak(4,n,tstar))
    # 曲率：ln(Q/p^2) = ln C - (kappa/2) v^2/n
    vs=[]; ls=[]
    for v in range(1,6):
        vs.append(v); ls.append(peak(4,n,tstar+v)-math.log(C))
    # 拟合 ln f = -(kappa/2) v^2/n
    num=sum((-l)*(v*v/n) for v,l in zip(vs,ls)); den=sum((v*v/n)**2 for v in vs)
    kap=2*num/den
    sig2=b*b*(1-b)*(1-b)
    Kpred=C/math.sqrt(1+kap*sig2)
    print('n=%5d t*=%5d C_peak=%.6f kappa=%.5f sigma^2=%.5f K_pred=%.5f (exact ratio=%.6f)'%(
        n,tstar,C,kap,sig2,Kpred,ratio_raw(n,4)))
